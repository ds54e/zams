"""Exercise generated event DPI functions without a simulator or analog deck."""
import subprocess
import unittest


def peer_run(command, **kwargs):
    from pathlib import Path
    import re
    source = Path(command[0]).with_name("zams_dpi.cpp").read_text()
    digest = re.search(r"ZAMS_COSIM_RUNNER_V4 ([0-9a-f]{64})", source)[1]
    kwargs["input"] = digest+"\n"+kwargs.get("input","")
    result = subprocess.run(command, **kwargs)
    prefix = "\nZAMS_COSIM_RUNNER_V4 "
    if result.stdout.startswith(prefix):
        result.stdout = result.stdout.split(prefix+digest+"\n",1)[1]
    return result


class Contract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        source = r"""
#include "zams_dpi.cpp"
int main(int argc, char **argv) {
    for (int i = 1; i < argc; ++i) {
        const char *op = argv[i];
        Tick tick = op[1] - '0';
        switch (op[0]) {
            case 'O': zams_open(tick); break;
            case 'D': zams_drive(tick, op + 2); break;
            case 'U': zams_unsettled(tick); break;
            case 'T': std::printf("%llu\n", zams_tick(std::strtoull(op+1, nullptr, 10))); break;
            case 'A': std::printf("%llu\n", zams_align_delay_fs(std::strtoull(op+1, nullptr, 10))); break;
            case 'W': std::printf("%llu\n", zams_deadline_delay_fs(std::strtoull(op+1, nullptr, 10))); break;
            case 'R': zams_renew(tick); break;
            default: return 2;
        }
    }
}
"""
        for directory in [".", "mixed"]:
            subprocess.run(["c++", "-std=c++14", "-x", "c++", "-", "-o", "peer"],
                           cwd=directory, check=True, text=True, input=source)

    def reject(self, calls, replies):
        result = peer_run(["./peer", *calls], input=replies, text=True,
                                capture_output=True, timeout=5)
        self.assertEqual(result.returncode, 1, (calls, replies, result))
        self.assertIn("ZAMS DPI:", result.stderr)
        return result.stdout

    def test_preempt_private_deadline(self):
        result = peer_run(
            ["./peer", "O0", "D001", "O1", "D1xz", "O4", "D410"],
            input="0\n-3\nz\n4\n1\n4\n", text=True, capture_output=True,
            check=True, timeout=5)
        self.assertEqual(result.stdout.split(), [
            "ZAMS_COSIM_RENEW_V4", "ZAMS_COSIM", "0", "ZAMS_COSIM", "0", "01",
            "ZAMS_COSIM", "1", "ZAMS_COSIM", "1", "xz",
            "ZAMS_COSIM", "4", "ZAMS_COSIM", "4", "10",
        ])

    def test_mixed_frame(self):
        payload = "10 xz 01 3ff0000000000000 1 10xz"
        replies = "0 8000000000000000\n4\n"
        def drive(bits):
            return peer_run(["mixed/peer", "O0", "D0" + bits, "W1"],
                                  input=replies, text=True, capture_output=True, timeout=5)

        prefix = "\nZAMS_COSIM_RENEW_V4\n\nZAMS_COSIM 0\n"
        result = drive(payload)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, prefix + f"\nZAMS_COSIM 0 {payload}\n39\n")
        for invalid in [payload.replace("xz ", ""), payload.replace("3ff", "ff"),
                        payload.replace(" 1 ", " 11 "), payload[:-4] + "1" * 54]:
            result = drive(invalid)
            self.assertEqual(result.returncode, 1)
            self.assertEqual(result.stdout, prefix)

    def test_alignment(self):
        result = peer_run(
            ["./peer", "T0", "A0", "A1", "A99", "T100", "A100", "A399", "T400"],
            text=True, capture_output=True, check=True, timeout=5)
        self.assertEqual(result.stdout, "0\n0\n99\n1\n1\n0\n1\n4\n")
        for op in ["T1", "T399", "T500", "A401", "A18446744073709551615", "W0"]:
            self.reject([op], "")
        self.reject(["O0", "D001", "W201"], "0\n-2\n")

    def test_unsettled(self):
        for calls, replies, tick in [
            ([], "", 0), (["O0"], "1\n", 0), (["O0", "D001"], "1\n-2\n", 2),
        ]:
            result = peer_run(["./peer", *calls, f"U{tick}"], input=replies,
                                    text=True, capture_output=True, check=True, timeout=5)
            self.assertTrue(result.stdout.endswith(f"\nZAMS_COSIM {tick} UNSETTLED\n"))
            self.assertEqual(result.stdout.count("ZAMS_COSIM_RENEW_V4"), 1)
        for calls in [["U1"], ["U0", "O0"], ["O0", "D001", "O1", "U2"]]:
            self.reject(calls, "0\n-2\n1\n")

    def test_order(self):
        for calls in [
            ["O1"], ["D001"], ["R0"], ["O0", "O0"], ["O0", "D101"],
            ["O0", "D001", "O0"], ["O0", "D001", "O3"],
            ["O0", "D001", "R1"], ["O0", "D001", "D001"],
        ]:
            self.reject(calls, "1\n-2\n1\n4\n")
        self.reject(["O0", "D001", "R2"], "1\n2\n4\n")
        self.reject(["O0", "D001", "O4", "D401", "O4"], "1\n4\n0\n4\n1\n")

    def test_payload(self):
        for payload in ["", "0", "101", "1a", "10 ", "10\nZAMS_COSIM 1"]:
            stdout = self.reject(["O0", "D0" + payload], "1\n4\n")
            self.assertEqual(stdout, "\nZAMS_COSIM_RENEW_V4\n\nZAMS_COSIM 0\n")
        for reply in ["", "0", "00\n", "2\n", "x\r\n", "\0\n"]:
            self.reject(["O0"], reply)

    def test_grants(self):
        for grant in ["", "0", "5", "-4", "+1", "1x", "-", "9223372036854775808",
                      "18446744073709551617", "0" * 21]:
            self.reject(["O0", "D001"], "1\n" + grant + "\n")
        self.reject(["O0", "D001", "R2"], "1\n-2\n2\n")
        self.reject(["O0", "D001", "O4", "D401"], "1\n4\n0\n3\n")


if __name__ == "__main__":
    unittest.main()
