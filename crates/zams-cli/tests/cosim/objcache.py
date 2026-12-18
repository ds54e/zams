"""Verilator OBJCACHE for repeated test builds in fresh scratch directories."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

compiler, *args = sys.argv[1:]
if args[-4:-2] != ["-c", "-o"] or not args[-1].endswith(".cpp"):
    os.execvp(compiler, [compiler, *args])

flags, output, source = args[:-4], Path(args[-2]), args[-1]
# Include all headers and defines. Ignore preprocessor line markers that
# refer to the temporary build directory, but retain any __FILE__ literals.
key = hashlib.sha256(subprocess.check_output([compiler, "--version"]))
key.update(os.fsencode(repr([shutil.which(compiler), *flags, Path(source).name])))
key.update(subprocess.check_output([compiler, *flags, "-E", "-P", source]))
cache = Path(os.environ["ZAMS_TEST_OBJECTS"])
cache.mkdir(exist_ok=True)
obj = cache / (key.hexdigest() + ".o")
if obj.exists():
    shutil.copyfile(obj, output)
else:
    subprocess.run([compiler, *args], check=True)
    with tempfile.TemporaryDirectory(dir=cache) as stage:
        temp = Path(stage) / output.name
        shutil.copyfile(output, temp)
        temp.replace(obj)
