//! A small edge manifest locates an immutable, content-addressed syntax tree.
//! Only eager includes belong to this tree. A guarded include starts its own
//! tree if selected, so inactive branches never require filesystem access.
use super::*;
use crate::compile::digest;
use std::io::{Read, Write};

// v14 strips inline comments after a quote closes on a continuation.
// v15 consumes SPICE headers and detects switches to Spectre in includes.
// v16 excludes trees with stripped nested .ends mismatches or misfolded continuations.
// v17 recognizes IP62 placeholder diodes and installed PDK includes.
// v18 preserves indexed pins and extracted names in continued SPICE cards.
// v19 selects the installed SG13CMOS5L typical corner for plain includes.
// v20 retains cards following .end in included files.
// v21 preserves $G_ node names on .global declarations.
// v22 separates sequential and compatibility parsing from ordinary analyses.
// v23 excludes numeric templates compiled before type-directed model binding.
const SCHEMA: &[u8] = b"zams-spice-cards-v23";
const MAX_BYTES: u64 = 256 << 20;

#[derive(Clone, Default)]
pub(super) struct Disk {
    directory: OnceLock<Option<PathBuf>>,
    pub(super) hashes: BTreeMap<PathBuf, String>,
    #[cfg(test)]
    hits: usize,
}

impl Disk {
    fn directory(&self) -> Option<&Path> {
        self.directory
            .get_or_init(|| {
                let dir = crate::compile::cache_dir(&Default::default())
                    .ok()?
                    .join("spice-cards");
                Self::open_directory(dir)
            })
            .as_deref()
            // A long-lived bin store can outlive the original directory.
            .filter(|dir| dir.symlink_metadata().is_ok_and(|m| m.is_dir()))
    }

    fn open_directory(dir: PathBuf) -> Option<PathBuf> {
        fs::create_dir_all(&dir).ok()?;
        let meta = dir.symlink_metadata().ok()?;
        (meta.is_dir() && !meta.permissions().readonly()).then_some(dir)
    }

    fn identity(&self, target: &IncludeTarget, invocation: Invocation) -> Option<String> {
        let mut key = Encoder(SCHEMA.to_vec());
        key.number(usize::from(invocation.sequential));
        key.number(usize::from(invocation.command == Some("compat")));
        key.string(target.0.to_str()?);
        key.string(target.1.as_deref().unwrap_or_default());
        key.string(self.hashes.get(&target.0)?);
        digest(&key.0[..]).ok()
    }

    fn read(&self, key: &str, ext: &str) -> Option<(Vec<u8>, String)> {
        let path = self.directory()?.join(format!("{key}.{ext}"));
        let meta = path.symlink_metadata().ok()?;
        if !meta.is_file() || !(128..=MAX_BYTES).contains(&meta.len()) {
            return None;
        }
        let mut file = crate::source_text::open_input_file(&path).ok()?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let opened = file.metadata().ok()?;
            if (opened.dev(), opened.ino()) != (meta.dev(), meta.ino()) {
                return None;
            }
        }
        // Bind the checksum to the lookup key as well as the payload, so
        // even a complete entry copied from another key is a miss.
        let mut data = vec![0; 64];
        file.read_exact(&mut data).ok()?;
        if data != key.as_bytes() {
            return None;
        }
        // Bound the read itself even if the entry grows after inspection.
        let remaining = meta.len() - 64;
        data.try_reserve_exact(remaining as usize + 1).ok()?;
        file.take(remaining + 1).read_to_end(&mut data).ok()?;
        if data.len() as u64 != meta.len() {
            return None;
        }
        let len = data.len() - 64;
        let checksum = digest(&data[..len]).ok()?;
        if checksum.as_bytes() != &data[len..] {
            return None;
        }
        data.truncate(len);
        Some((data, checksum))
    }

    fn write(&self, key: &str, ext: &str, data: Encoder) -> Option<()> {
        let dir = self.directory()?;
        if data.0.len() as u64 + 64 > MAX_BYTES {
            return None;
        }
        let tmp = crate::Scratch::in_dir(dir).ok()?;
        let path = tmp.0.join("entry");
        let mut file = fs::File::create_new(&path).ok()?;
        file.write_all(&data.0).ok()?;
        file.write_all(digest(&data.0[..]).ok()?.as_bytes()).ok()?;
        drop(file);
        zams_cli::publish::replace_regular(&path, &dir.join(format!("{key}.{ext}"))).ok()
    }
}

// Keep large bin payloads out of the eager tree. Address a selected body
// by the same manifest checksum (all source hashes and section identities),
// section ordinal and physical line. No evaluated binding belongs here.
pub(crate) struct BinStore {
    disk: Disk,
    prefix: Encoder,
}

impl BinStore {
    fn attach(disk: &Disk, tree: &str, index: usize, cards: &ParsedCards) {
        if cards.bins.is_empty() {
            return;
        }
        let mut prefix = Encoder(tree.as_bytes().to_vec());
        prefix.number(index);
        let store = Arc::new(Self {
            disk: Disk {
                directory: disk.directory.clone(),
                ..Default::default()
            },
            prefix,
        });
        for card in cards.bins.values() {
            card.attach(&store);
        }
    }

    fn key(&self, line: usize) -> Option<String> {
        let mut key = Encoder(self.prefix.0.clone());
        key.number(line);
        digest(&key.0[..]).ok()
    }

    pub(crate) fn read<T>(
        &self,
        line: usize,
        decode: impl FnOnce(&mut Decoder) -> Option<T>,
    ) -> Option<T> {
        let (data, _) = self.disk.read(&self.key(line)?, "bin")?;
        let mut input = Decoder(&data[64..]);
        let value = decode(&mut input)?;
        input.0.is_empty().then_some(value)
    }

    pub(crate) fn write(&self, line: usize, encode: impl FnOnce(&mut Encoder)) -> Option<()> {
        let key = self.key(line)?;
        let mut out = Encoder(key.as_bytes().to_vec());
        encode(&mut out);
        self.disk.write(&key, "bin", out)
    }
}

impl CardCache {
    pub(super) fn restore(&mut self, root: &IncludeTarget, invocation: Invocation) -> Option<()> {
        let root_key = self.disk.identity(root, invocation)?;
        // The verified manifest checksum is also the tree key.
        let (manifest, key) = self.disk.read(&root_key, "deps")?;
        let mut edges = Decoder(&manifest[64..]);
        let mut targets = vec![root.clone()];
        let mut expected = BTreeMap::from([(root.clone(), root_key.as_str())]);
        let mut validated = Vec::new();
        let mut parent_index = 0;
        let mut source = self.sources.get(&root.0)?.clone();
        let mut lines = source.lines().enumerate().peekable();
        while !edges.0.is_empty() {
            let parent = edges.number()?;
            let target = targets.get(parent)?;
            // A changed parent could have removed or guarded this edge.
            // Check its snapshot before resolving any child path.
            if parent != parent_index {
                if parent < parent_index {
                    return None;
                }
                source = self.source(&target.0).ok()?.clone();
                if self.disk.identity(target, invocation)? != *expected.get(target)? {
                    return None;
                }
                parent_index = parent;
                lines = source.lines().enumerate().peekable();
            }
            let origin = SourceLine {
                file: target.0.as_path().into(),
                line: edges.number()?,
            };
            let raw = edges.string()?;
            let hash = edges.string()?;
            // Publication visits each parent's eager edges in physical order.
            // Never resolve a path supplied only by the manifest.
            let (_, physical) = lines.find(|(i, _)| *i + 1 == origin.line)?;
            let mut state = PhysicalCards::default();
            let head = state.line(physical);
            if hash.len() != 64 || fold_continuations(head, &mut lines, &mut state) != raw {
                return None;
            }
            let (cmd, args) = split(raw);
            if !is_include(cmd) && !is_bare_include(cmd, args) {
                return None;
            }
            let child = Include::resolve(raw, &origin).ok()?.target;
            match expected.insert(child.clone(), hash) {
                None => targets.push(child.clone()),
                Some(old) if hash != old => return None,
                _ => {}
            }
            validated.push((parent, origin.line, raw, child));
        }
        let decoded = self.read_tree(&key, &targets, invocation)?;
        let mut validated = validated.into_iter();
        let mut parsed = Vec::new();
        for (index, (target, cards)) in targets.into_iter().zip(decoded).enumerate() {
            if index != 0 && self.disk.identity(&target, invocation)? != *expected.get(&target)? {
                return None;
            }
            // Bind each action to exactly the edge checked above. Repeated
            // edges still replay in deck order against the caller's stack.
            for (_, action) in &cards.actions {
                if let Action::Include(edge) = action {
                    let (parent, line, raw, child) = validated.next()?;
                    if (parent, line, raw) != (index, edge.origin.line, edge.raw.as_str()) {
                        return None;
                    }
                    edge.target.set(child).ok()?;
                }
            }
            BinStore::attach(&self.disk, &key, index, &cards);
            parsed.push((target, Arc::new(cards)));
        }
        if validated.next().is_some() {
            return None;
        }
        // Commit only complete trees, preserving sections shared by roots.
        for (target, cards) in parsed {
            self.sections.entry(target).or_insert(cards);
        }
        #[cfg(test)]
        {
            self.disk.hits += 1;
        }
        Some(())
    }

    // Independent model files dominate a warm load. Overlap their full
    // byte hashes with tree verification and decoding. Only leaf files
    // remain. Decoded cards stay private until every digest has matched.
    fn read_tree(
        &mut self,
        key: &str,
        targets: &[IncludeTarget],
        invocation: Invocation,
    ) -> Option<Vec<ParsedCards>> {
        std::thread::scope(|scope| {
            let mut reads = BTreeMap::new();
            for (path, _) in targets {
                if self.sources.contains_key(path) || reads.contains_key(path) {
                    continue;
                }
                if reads.len() < 2 && path.metadata().ok()?.len() >= 256 << 10 {
                    let (send, receive) = std::sync::mpsc::channel();
                    if let Ok(worker) = std::thread::Builder::new().spawn_scoped(scope, move || {
                        Self::snapshot(path, |src| {
                            let _ = send.send(src.clone());
                        })
                    }) {
                        reads.insert(path, (worker, receive));
                        continue;
                    }
                }
                self.source(path).ok()?;
            }
            if !reads.is_empty() && targets[0].0.ends_with(crate::pdk::SKY_INDEX) {
                let _ = std::thread::Builder::new()
                    .spawn_scoped(scope, || crate::pdk::prefetch_engine(&targets[0].0));
            }
            let (tree, _) = self.disk.read(key, "tree")?;
            let mut input = Decoder(&tree[64..]);
            let mut pending = BTreeMap::new();
            let mut decoded = Vec::new();
            for (path, _) in targets {
                let src = if let Some(src) = self.sources.get(path) {
                    src
                } else {
                    if !pending.contains_key(path) {
                        pending.insert(path, reads.get(path)?.1.recv().ok()?);
                    }
                    pending.get(path)?
                };
                decoded.push(ParsedCards::decode(&mut input, path, src, invocation)?);
            }
            for (path, (worker, _)) in reads {
                let (src, hash) = worker.join().ok()?.ok()?;
                self.sources.insert(path.clone(), src);
                self.disk.hashes.insert(path.clone(), hash);
            }
            input.0.is_empty().then_some(decoded)
        })
    }

    pub(super) fn publish(&self, root: &IncludeTarget, invocation: Invocation) -> Option<()> {
        self.disk.directory()?;
        let root_key = self.disk.identity(root, invocation)?;
        let mut manifest = Encoder(root_key.as_bytes().to_vec());
        let mut targets = vec![root.clone()];
        let mut seen = BTreeSet::from([root.clone()]);
        let mut index = 0;
        while index < targets.len() {
            let parsed = self.sections.get(&targets[index])?;
            for (_, action) in &parsed.actions {
                if let Action::Include(edge) = action {
                    let child = edge.target.get()?;
                    // Record every edge, even two symlinks that currently
                    // resolve to one file. Either can be retargeted later.
                    manifest.number(index);
                    manifest.number(edge.origin.line);
                    manifest.string(&edge.raw);
                    manifest.string(&self.disk.identity(child, invocation)?);
                    if seen.insert(child.clone()) {
                        targets.push(child.clone());
                    }
                }
            }
            index += 1;
        }
        let key = digest(&manifest.0[..]).ok()?;
        let mut tree = Encoder(key.as_bytes().to_vec());
        for (index, target) in targets.into_iter().enumerate() {
            let cards = self.sections.get(&target)?;
            cards.encode(&mut tree)?;
            BinStore::attach(&self.disk, &key, index, cards);
        }
        self.disk.write(&key, "tree", tree)?;
        self.disk.write(&root_key, "deps", manifest)
    }
}

// No allocation from untrusted lengths. Each field must fit in the remaining
// payload. Floating-point literals are stored by bits, never as decimals.
pub(crate) struct Encoder(Vec<u8>);
impl Encoder {
    pub(crate) fn number(&mut self, n: usize) {
        self.0.extend_from_slice(&(n as u64).to_le_bytes());
    }
    pub(crate) fn string(&mut self, s: &str) {
        self.number(s.len());
        self.0.extend_from_slice(s.as_bytes());
    }
    // PSP and binned BSIM4 use the same ordered numeric syntax. Only
    // dynamic slots need an expression, each rebound by its own renderer.
    pub(crate) fn model_fields<'a>(
        &mut self,
        numeric: impl ExactSizeIterator<Item = (&'a str, f64)>,
        dynamic: impl ExactSizeIterator<Item = (usize, &'a str)>,
        reads: &[String],
    ) {
        self.number(numeric.len());
        for (name, x) in numeric {
            self.string(name);
            self.literal(Some(x));
        }
        self.number(dynamic.len());
        for (index, expr) in dynamic {
            self.number(index);
            self.string(expr);
        }
        self.number(reads.len());
        for name in reads {
            self.string(name);
        }
    }
    pub(crate) fn literal(&mut self, x: Option<f64>) {
        self.0
            .extend_from_slice(&x.unwrap_or(f64::NAN).to_le_bytes());
    }
}

pub(crate) struct Decoder<'a>(&'a [u8]);
impl<'a> Decoder<'a> {
    fn bytes(&mut self, n: usize) -> Option<&'a [u8]> {
        let (v, rest) = self.0.split_at_checked(n)?;
        self.0 = rest;
        Some(v)
    }
    pub(crate) fn number(&mut self) -> Option<usize> {
        u64::from_le_bytes(self.bytes(8)?.try_into().ok()?)
            .try_into()
            .ok()
    }
    // Divide first so even a u64::MAX count cannot overflow the check.
    fn count(&mut self, min_bytes: usize) -> Option<usize> {
        let n = self.number()?;
        (n <= self.0.len() / min_bytes).then_some(n)
    }
    // Literal names are offsets into one retained card. Their sorted order
    // need not be physical order, but expanding them cannot copy more bytes
    // than the card contains. Check before building the typed table.
    fn check_literal_spans(&self, mut budget: usize) -> Option<()> {
        let mut fields = Self(self.0);
        for _ in 0..fields.count(24)? {
            let start = fields.number()?;
            let end = fields.number()?;
            budget = budget.checked_sub(end.checked_sub(start)?)?;
            fields.bytes(8)?; // literal
        }
        Some(())
    }
    // Each bin can belong to only one group. Check this before the geometry
    // reader copies a potentially long model name for every member.
    fn check_groups(&self, bins: usize) -> Option<()> {
        let mut groups = Self(self.0);
        let count = groups.count(32)?;
        if count > bins {
            return None;
        }
        let mut seen = vec![false; bins];
        for _ in 0..count {
            let n = groups.count(24)?;
            if n == 0 || n > bins {
                return None;
            }
            for _ in 0..n {
                if std::mem::replace(seen.get_mut(groups.number()?)?, true) {
                    return None;
                }
            }
            groups.bytes(n * 16)?; // two permutations, checked by decode_geometry
        }
        Some(())
    }
    pub(crate) fn string(&mut self) -> Option<&'a str> {
        let n = self.number()?;
        std::str::from_utf8(self.bytes(n)?).ok()
    }
    pub(crate) fn boolean(&mut self) -> Option<bool> {
        match self.number()? {
            0 => Some(false),
            1 => Some(true),
            _ => None,
        }
    }
    pub(crate) fn model_fields(
        &mut self,
        mut numeric: impl FnMut(&str, f64),
        mut dynamic: impl FnMut(usize, &str) -> Option<()>,
    ) -> Option<Vec<String>> {
        let count = self.count(17)?; // length, nonempty name and literal
        for _ in 0..count {
            let name = self.string()?;
            if !name.starts_with(|c: char| c.is_ascii_alphabetic() || c == '_')
                || !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
            {
                return None;
            }
            numeric(name, self.literal()??);
        }
        let mut previous = None;
        for _ in 0..self.count(16)? {
            let i = self.number()?;
            if i >= count || previous.is_some_and(|prev| prev >= i) {
                return None;
            }
            let rhs = self.string()?;
            if !crate::front::grouped_operand(rhs) {
                return None;
            }
            dynamic(i, rhs)?;
            previous = Some(i);
        }
        let mut reads = Vec::<String>::new();
        for _ in 0..self.count(9)? {
            let name = self.string()?;
            if name.is_empty() || reads.last().is_some_and(|s| s.as_str() >= name) {
                return None;
            }
            reads.push(name.to_owned());
        }
        Some(reads)
    }
    pub(crate) fn literal(&mut self) -> Option<Option<f64>> {
        let x = f64::from_le_bytes(self.bytes(8)?.try_into().ok()?);
        if x.to_bits() == f64::NAN.to_bits() {
            Some(None)
        } else {
            x.is_finite().then_some(Some(x))
        }
    }
}

impl ParsedCards {
    fn encode(&self, out: &mut Encoder) -> Option<()> {
        out.string(self.first_section.as_deref().unwrap_or_default());
        out.number(self.lines.len());
        for line in &self.lines {
            let origin = line.source.as_ref()?;
            out.number(origin.line);
            out.string(&line.text);
            if let Some(card) = self.bins.get(&(origin.line, origin.file.clone())) {
                out.number(1);
                card.encode(out)?;
            } else if let Some(table) = parameters::Literals::compile(line) {
                out.number(3);
                table.encode(out);
            } else if let Some(template) = psp::Template::compile(line) {
                out.number(2);
                template.encode(out);
            } else {
                out.number(0);
            }
        }
        bins::encode_geometry(&self.bins, out);
        out.number(self.actions.len());
        for (index, action) in &self.actions {
            out.number(*index);
            match action {
                Action::Stitch(_) => return None,
                Action::RcRun {
                    first, start, end, ..
                } => {
                    out.number(3);
                    out.number(first.line);
                    out.number(*start);
                    out.number(*end);
                }
                Action::Include(edge) => {
                    out.number(0);
                    out.number(edge.origin.line);
                    out.string(&edge.raw);
                }
                Action::Deferred((_, line)) => {
                    out.number(1);
                    out.number(*line);
                }
                Action::Control(block, guarded) => {
                    out.number(2);
                    out.number(*guarded as usize);
                    out.number(block.opening);
                }
            }
        }
        Some(())
    }

    fn decode(
        input: &mut Decoder,
        path: &Path,
        src: &Arc<String>,
        invocation: Invocation,
    ) -> Option<Self> {
        let file: Arc<Path> = path.into();
        let physical_lines = src.lines().count();
        let origin = |line: usize| {
            (line > 0 && line <= physical_lines).then(|| SourceLine {
                file: file.clone(),
                line,
            })
        };
        let section = input.string()?;
        let mut parsed = Self {
            first_section: (!section.is_empty()).then(|| section.to_owned()),
            ..Self::default()
        };
        let count = input.count(24)?; // origin, string length and kind
        if count > physical_lines {
            return None;
        }
        let mut last_line = 0;
        for _ in 0..count {
            let source = origin(input.number()?)?;
            if source.line <= last_line {
                return None;
            }
            last_line = source.line;
            let site = (file.clone(), source.line);
            let line = SpiceLine {
                source: Some(source),
                text: input.string()?.into(),
            };
            match input.number()? {
                0 => {}
                1 => {
                    parsed
                        .bins
                        .insert((site.1, site.0), bins::Card::decode(input, src, &line)?);
                }
                2 => {
                    parsed
                        .psp
                        .insert(site, psp::Template::decode(input, &line)?);
                }
                3 => {
                    input.check_literal_spans(line.text.len())?;
                    parsed
                        .literals
                        .insert(site, parameters::Literals::decode(input, &line)?);
                }
                _ => return None,
            }
            parsed.lines.push(line);
        }
        input.check_groups(parsed.bins.len())?;
        bins::decode_geometry(&parsed.bins, input)?;
        let mut source_lines = src.lines().enumerate();
        let mut previous = 0;
        let mut last_action = 0;
        let actions = input.count(24)?; // index, kind and at least one operand
        if actions > physical_lines {
            return None;
        }
        for _ in 0..actions {
            let index = input.number()?;
            if index < previous || index > parsed.lines.len() {
                return None;
            }
            previous = index;
            let kind = input.number()?;
            let guarded = kind == 2 && input.boolean()?;
            let site = origin(input.number()?)?;
            // Actions are interleaved with the retained cards. Only a
            // deferred include also has its own card at the insertion site.
            if site.line <= last_action
                || (index > 0 && site.line <= parsed.lines[index - 1].source.as_ref()?.line)
                || (kind != 1
                    && index < count
                    && site.line >= parsed.lines[index].source.as_ref()?.line)
            {
                return None;
            }
            last_action = site.line;
            let action = match kind {
                0 => Action::Include(EagerInclude {
                    origin: site,
                    raw: input.string()?.into(),
                    target: OnceLock::new(),
                }),
                1 => {
                    let line = site.line;
                    let card = parsed.lines.get(index)?;
                    if card.source.as_ref()?.line != line || !is_include(split(&card.text).0) {
                        return None;
                    }
                    Action::Deferred((file.clone(), line))
                }
                2 => {
                    // Replay the small batch language in source order so typed
                    // output directives and option checks share the cold parser.
                    let opening = site;
                    let (_, raw) = source_lines.find(|(i, _)| *i + 1 == opening.line)?;
                    let (cmd, args) = split(physical_card(raw, None));
                    if !cmd.eq_ignore_ascii_case(".control") {
                        return None;
                    }
                    let block = ControlBlock::read_with_invocation(
                        invocation,
                        &mut source_lines,
                        opening,
                        args,
                        path.parent()?,
                    )
                    .ok()?;
                    Action::Control(block, guarded)
                }
                3 => {
                    let first = site;
                    let start = input.number()?;
                    let end = input.number()?;
                    // The cold parser leaves the final card in lines for
                    // continuations. Recover both endpoints from the same
                    // forward cursor to reject partial and overlapping runs.
                    let next = parsed.lines.get(index)?.source.as_ref()?.line;
                    let (_, raw) = source_lines.find(|(i, _)| *i + 1 == first.line)?;
                    let (_, tail) = source_lines.find(|(i, _)| *i + 1 == next)?;
                    let card = physical_card(raw, None);
                    let offset = |s: &str| s.as_ptr() as usize - src.as_ptr() as usize;
                    if !card.starts_with(['R', 'r', 'C', 'c'])
                        || start != offset(card)
                        || end != start + src.get(start..offset(tail))?.trim_end().len()
                    {
                        return None;
                    }
                    Action::RcRun {
                        first,
                        src: src.clone(),
                        start,
                        end,
                    }
                }
                _ => return None,
            };
            parsed.actions.push((index, action));
        }
        Some(parsed)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Fixture {
        pdk: crate::Scratch,
        cache: crate::Scratch,
    }

    impl Fixture {
        fn new() -> Result<Self> {
            let pdk = crate::Scratch::new()?;
            let cache = crate::Scratch::new()?;
            fs::write(
                pdk.0.join("deck.sp"),
                "bins\n.lib kit.lib TT\nM1 d g 0 0 nch l=1u w=1u",
            )?;
            fs::write(
                pdk.0.join("kit.lib"),
                ".lib tt\n.include mid.inc\n.endl\n.lib ss\n.include unused\n.endl",
            )?;
            fs::write(pdk.0.join("mid.inc"), ".include leaf.inc")?;
            fs::write(
                pdk.0.join("leaf.inc"),
                ".model nch.1 nmos level=54 lmin=0 lmax=2u
+ wmin=0 wmax=2u vth0=.4
.model nch.2 nmos level=54 lmin=0 lmax=2u wmin=2u wmax=4u
+ vth0={unused}",
            )?;
            Ok(Self { pdk, cache })
        }

        fn read_cards(&self) -> Result<Cards> {
            let mut cache = CardCache::default();
            cache
                .disk
                .directory
                .set(Disk::open_directory(self.cache.0.clone()))
                .unwrap();
            let mut cards = Cards::default();
            let path = zams_api::clean_canonicalize(&self.pdk.0.join("deck.sp"))?;
            cards.read_root(&path, &path, &mut cache)?;
            cards.preloaded = cache;
            Ok(cards)
        }

        fn load(&self) -> Result<(usize, u64)> {
            let cards = self.read_cards()?;
            let hits = cards.preloaded.disk.hits;
            assert_eq!(cards.inputs.len(), 4);
            assert_eq!(cards.preloaded.bins.len(), 2);
            assert!(!cards.lines.iter().any(|l| l.text.contains("vth0")));
            let deck = crate::front::Template::new(&cards, 0)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            let model = &deck.models[&deck.elements()[0].args[0]];
            let value = model
                .numeric
                .iter()
                .find(|(name, _)| name == "vth0")
                .unwrap()
                .1;
            Ok((hits, value.to_bits()))
        }
    }

    #[test]
    fn issue_1464_root_end_is_independent_of_cached_include_syntax() -> Result<()> {
        let fixture = Fixture::new()?;
        let leaf = zams_api::clean_canonicalize(&fixture.pdk.0.join("leaf.inc"))?;
        fs::write(&leaf, "* shared\nR1 a 0 1k\n.end\nR2 b 0 1k\n")?;
        fs::write(
            fixture.pdk.0.join("deck.sp"),
            "* wrapper\n.include leaf.inc",
        )?;
        for hits in [0, 1] {
            let mut cache = CardCache::default();
            cache
                .disk
                .directory
                .set(Disk::open_directory(fixture.cache.0.clone()))
                .unwrap();
            let read = |cache: &mut CardCache, file: &Path| -> Result<Vec<String>> {
                let mut cards = Cards::default();
                cards.read_root(file, file, cache)?;
                Ok(cards.lines.into_iter().map(|line| line.text).collect())
            };
            assert_eq!(read(&mut cache, &leaf)?, ["R1 a 0 1k"]);
            assert!(cache.sections.is_empty());
            assert_eq!(cache.disk.hits, 0);
            let root = zams_api::clean_canonicalize(&fixture.pdk.0.join("deck.sp"))?;
            assert_eq!(read(&mut cache, &root)?, ["R1 a 0 1k", "R2 b 0 1k"]);
            assert!(cache.sections.contains_key(&(leaf.clone(), None)));
            assert_eq!(read(&mut cache, &leaf)?, ["R1 a 0 1k"]);
            assert_eq!(read(&mut cache, &root)?, ["R1 a 0 1k", "R2 b 0 1k"]);
            assert_eq!(cache.disk.hits, hits);
        }
        Ok(())
    }

    #[test]
    fn rc_run_replays_locations_comments_and_final_continuation() -> Result<()> {
        let fixture = Fixture::new()?;
        fs::write(
            fixture.pdk.0.join("deck.sp"),
            "pex\n.include leaf.inc\nX1 in cell",
        )?;
        fs::write(
            fixture.pdk.0.join("leaf.inc"),
            ".subckt cell in\r\n  R1 in n 1 ; lead\r\n c1 n 0 2p // cap\r\n R2 n 0 3\n* comment\n+ tc=1\n.ends",
        )?;
        for hits in [0, 1] {
            let cards = fixture.read_cards()?;
            assert_eq!(cards.preloaded.disk.hits, hits);
            let lines: Vec<_> = cards.lines[1..4]
                .iter()
                .map(|l| (l.source.as_ref().unwrap().line, l.text.as_str()))
                .collect();
            assert_eq!(
                lines,
                [(2, "R1 in n 1"), (3, "c1 n 0 2p"), (4, "R2 n 0 3 tc=1")]
            );
        }
        Ok(())
    }

    #[test]
    fn cached_psp_partial_groups_preserve_cold_precedence() -> Result<()> {
        let fixture = Fixture::new()?;
        fs::write(
            fixture.pdk.0.join("deck.sp"),
            "psp\n.param k=-2\n.include leaf.inc\nN1 a 0 dev",
        )?;
        for operand in ["{k}^2", "'k'^2", "{k}^{2}"] {
            fs::write(
                fixture.pdk.0.join("leaf.inc"),
                format!(".model dev PSP103VA vfbo={operand}"),
            )?;
            let load = |hits| -> Result<_> {
                let cards = fixture.read_cards()?;
                assert_eq!(cards.preloaded.disk.hits, hits);
                assert!(cards.preloaded.psp.is_empty());
                let deck = crate::front::Template::new(&cards, 0)?
                    .elaborate(0, &mut BTreeSet::new())?
                    .0;
                Ok(deck.models["dev"].numeric[0].1.to_bits())
            };
            let cold = load(0)?;
            assert_eq!(cold, (-4.0f64).to_bits(), "{operand}");
            assert_eq!(load(1)?, cold, "{operand}");
        }
        Ok(())
    }

    #[test]
    fn cached_model_fields_reject_incomplete_or_multiple_groups() {
        for rhs in ["{k}^2", "{k}+{k}", "'k'+'k'", "{k", "'k", "{k}}"] {
            let mut out = Encoder(Vec::new());
            out.model_fields([("vfbo", 0.)].into_iter(), [(0, rhs)].into_iter(), &[]);
            assert!(
                Decoder(&out.0)
                    .model_fields(|_, _| {}, |_, _| Some(()))
                    .is_none(),
                "{rhs}"
            );
        }
        assert!(crate::front::grouped_operand("{{k}+1}"));
        assert!(crate::front::grouped_operand("'k+1'"));
    }

    #[test]
    fn cached_psp_literals_preserve_order_and_rebind_each_instance() -> Result<()> {
        let fixture = Fixture::new()?;
        fs::write(
            fixture.pdk.0.join("deck.sp"),
            "psp\n.include leaf.inc\nX1 a cell k=1\nX2 b cell k=1.0000000000000002\nX3 c cell k=1",
        )?;
        fs::write(
            fixture.pdk.0.join("leaf.inc"),
            ".subckt cell p k=0\n.model dev PSP103VA type=+1 level=103.60\n+ off=-0 vfbo='k*2'\nN1 p 0 dev\n.ends",
        )?;
        let load = |hits| -> Result<_> {
            let cards = fixture.read_cards()?;
            assert_eq!(cards.preloaded.disk.hits, hits);
            assert_eq!(cards.preloaded.psp.len(), hits);
            let deck = crate::front::Template::new(&cards, 0)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            let models: Vec<_> = deck
                .elements()
                .iter()
                .map(|e| {
                    let card = &deck.models[&e.args[0]];
                    card.numeric
                        .iter()
                        .map(|(k, v)| (k.clone(), v.to_bits()))
                        .collect::<Vec<_>>()
                })
                .collect();
            assert_eq!(models.len(), 3);
            assert_eq!(models[0][2], ("off".to_owned(), (-0.0f64).to_bits()));
            assert_eq!(models[0][3], ("vfbo".to_owned(), 2.0f64.to_bits()));
            assert_ne!(models[0], models[1]);
            assert_eq!(models[0], models[2]);
            Ok(models)
        };
        assert_eq!(load(0)?, load(1)?);
        Ok(())
    }

    #[test]
    fn cached_corner_and_selected_bin_preserve_bits_and_rebind() -> Result<()> {
        let fixture = Fixture::new()?;
        let root = fixture.pdk.0.join("deck.sp");
        let leaf = fixture.pdk.0.join("leaf.inc");
        let table: String = (0..256)
            .map(|i| format!(" coefficient_{i}={i}.125"))
            .collect();
        let model = format!(
            ".param{table} COEFFICIENT_1=1.0000000000000002 signed=-0
.subckt cell d offset=0 size=1u
.model nch.1 nmos lmin=0 lmax=2u wmin=0 wmax=2u
* {}
+ level=54 vth0={{coefficient_1+offset}} voff=-0 tnom={{temper}} u0=0.125
.model nch.2 nmos lmin=0 lmax=2u wmin=2u wmax=4u level=54 vth0=9
M1 d g 0 0 nch l=1u w={{size}}
.ends",
            "x".repeat(4096)
        );
        fs::write(&leaf, &model)?;
        let load = |hits, temp, size| -> Result<_> {
            fs::write(&root, format!(
                "bins\n.lib kit.lib tt\n.options temp={temp}\nX1 a cell\nX2 b cell offset=2 size={size}u"
            ))?;
            let cards = fixture.read_cards()?;
            assert_eq!(cards.preloaded.disk.hits, hits);
            assert_eq!(cards.preloaded.literals.len(), hits);
            let deck = crate::front::Template::new(&cards, 0)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            let params = deck
                .parameters
                .iter()
                .map(|(k, x)| (k.clone(), x.to_bits()))
                .collect::<Vec<_>>();
            let models = deck
                .elements()
                .iter()
                .map(|e| {
                    let card = &deck.models[&e.args[0]];
                    card.numeric
                        .iter()
                        .map(|(k, x)| (k.clone(), x.to_bits()))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            assert_eq!(deck.parameters["signed"].to_bits(), (-0f64).to_bits());
            assert_eq!(
                deck.parameters["coefficient_1"].to_bits(),
                1.0000000000000002f64.to_bits()
            );
            assert!(models[0].contains(&("voff".into(), (-0f64).to_bits())));
            assert!(models[0].contains(&("tnom".into(), (temp as f64).to_bits())));
            assert!(
                models[1].contains(&("vth0".into(), if size == 1 { 3f64 } else { 9f64 }.to_bits()))
            );
            Ok((params, models))
        };
        let cold = load(0, 27, 1)?;
        let bin = fs::read_dir(&fixture.cache.0)?
            .map(|e| e.unwrap().path())
            .find(|p| p.extension().unwrap() == "bin")
            .unwrap();
        // A hit must consume the typed entry, without recompiling it.
        let epoch =
            std::time::SystemTime::UNIX_EPOCH + std::time::Duration::from_secs(1_000_000_000);
        fs::File::options()
            .write(true)
            .open(&bin)?
            .set_modified(epoch)?;
        assert_eq!(cold, load(1, 27, 1)?);
        assert_ne!(cold, load(1, 80, 3)?);
        assert_eq!(bin.metadata()?.modified()?, epoch);
        let saved = fs::read(&bin)?;
        fs::write(&bin, b"truncated")?;
        assert_eq!(cold, load(1, 27, 1)?);
        assert_eq!(saved, fs::read(bin)?);
        let modified = leaf.metadata()?.modified()?;
        fs::write(&leaf, model.replace("u0=0.125", "u0=0.625"))?;
        fs::File::options()
            .write(true)
            .open(&leaf)?
            .set_modified(modified)?;
        let edited = load(0, 27, 1)?;
        assert_ne!(edited, cold);
        assert_eq!(edited, load(1, 27, 1)?);
        Ok(())
    }

    #[test]
    fn snapshot_hashes_original_encoding_before_decoding() -> Result<()> {
        let fixture = Fixture::new()?;
        let path = fixture.pdk.0.join("leaf.inc");
        let mut hashes = BTreeSet::new();
        for raw in [
            "café".as_bytes(),
            "\u{feff}café".as_bytes(),
            b"caf\xe9",
            b"\xef\xbb\xbfcaf\xe9",
        ] {
            fs::write(&path, raw)?;
            let mut ready = None;
            let (src, hash) = CardCache::snapshot(&path, |s| ready = Some(s.clone()))?;
            assert!(Arc::ptr_eq(&src, &ready.unwrap()));
            assert_eq!(src.as_str(), "café");
            assert_eq!(hash, digest(raw)?);
            assert!(hashes.insert(hash));
        }
        Ok(())
    }

    #[test]
    fn large_leaf_snapshots_invalidate_on_same_size_same_mtime_edits() -> Result<()> {
        let fixture = Fixture::new()?;
        fs::write(
            fixture.pdk.0.join("mid.inc"),
            ".include a.inc\n.include b.inc",
        )?;
        for name in ["a", "b"] {
            fs::write(
                fixture.pdk.0.join(format!("{name}.inc")),
                format!("*{}\n.param {name}=1", " ".repeat(270_000)),
            )?;
        }
        for (hits, expected) in [(0, "b=1"), (1, "b=1"), (0, "b=2"), (1, "b=2")] {
            if hits == 0 && expected == "b=2" {
                let path = fixture.pdk.0.join("b.inc");
                let mtime = path.metadata()?.modified()?;
                fs::write(&path, fs::read_to_string(&path)?.replace("b=1", "b=2"))?;
                fs::File::options()
                    .write(true)
                    .open(path)?
                    .set_modified(mtime)?;
            }
            let cards = fixture.read_cards()?;
            assert_eq!(cards.preloaded.disk.hits, hits);
            assert_eq!(cards.lines[1].text, format!(".param {expected}"));
        }
        Ok(())
    }

    #[test]
    fn cache_replays_every_bare_run_with_its_physical_line() -> Result<()> {
        let fixture = Fixture::new()?;
        fs::write(fixture.pdk.0.join("deck.sp"), "runs\n.include batch.inc")?;
        fs::write(
            fixture.pdk.0.join("batch.inc"),
            ".control\nrun\ntran 1n 2n\nRUN\nrun\n.endc",
        )?;
        for hits in [0, 1] {
            let cards = fixture.read_cards()?;
            assert_eq!(cards.preloaded.disk.hits, hits);
            let lines: Vec<_> = cards
                .lines
                .iter()
                .filter(|l| l.text == RUN)
                .map(|l| l.source.as_ref().unwrap().line)
                .collect();
            assert_eq!(lines, [2, 4, 5]);
        }
        Ok(())
    }

    #[test]
    fn folded_agauss_draws_are_per_instance_across_cache_misses_and_hits() -> Result<()> {
        let fixture = Fixture::new()?;
        fs::write(
            fixture.pdk.0.join("deck.sp"),
            "draws\n.include cell.inc\nX1 d g cell\nX2 d g cell",
        )?;
        let cell = fixture.pdk.0.join("cell.inc");
        fs::write(
            &cell,
            ".subckt cell d g
.model nch.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u vth0={agauss
+ (.4,.01,1)}
M1 d g 0 0 nch l=1u w=1u
.ends",
        )?;

        let draws = |hits| -> Result<_> {
            let cards = fixture.read_cards()?;
            assert_eq!(cards.preloaded.disk.hits, hits);
            assert!(cards.has_spice_draws());
            let deck = crate::front::Template::new(&cards, 93)?
                .elaborate(0, &mut BTreeSet::new())?
                .0;
            let values: Vec<_> = deck
                .elements()
                .iter()
                .map(|mos| {
                    deck.models[&mos.args[0]]
                        .numeric
                        .iter()
                        .find(|(k, _)| k == "vth0")
                        .unwrap()
                        .1
                        .to_bits()
                })
                .collect();
            assert_eq!(values.len(), 2);
            assert_ne!(values[0], values[1]);
            Ok(values)
        };
        assert_eq!(draws(0)?, draws(1)?);
        Ok(())
    }

    #[test]
    fn v2_random_flags_are_outside_the_cache_namespace() -> Result<()> {
        let fixture = Fixture::new()?;
        let path = zams_api::clean_canonicalize(&fixture.pdk.0.join("kit.lib"))?;
        let hash = digest(&fs::read(&path)?[..])?;
        let cards = fixture.read_cards()?;
        let disk = &cards.preloaded.disk;
        let key = disk
            .identity(&(path.clone(), Some("tt".into())), cards.invocation)
            .unwrap();
        for schema in [
            b"zams-spice-cards-v2",
            b"zams-spice-cards-v3",
            b"zams-spice-cards-v4",
            b"zams-spice-cards-v5",
            b"zams-spice-cards-v6",
            b"zams-spice-cards-v7",
            b"zams-spice-cards-v8",
        ] {
            let mut old = Encoder(schema.to_vec());
            old.string(path.to_str().unwrap());
            old.string("tt");
            old.string(&hash);
            assert_ne!(key, digest(&old.0[..])?);
        }
        assert!(disk.read(&key, "deps").is_some());
        Ok(())
    }

    #[test]
    fn section_only_includes_require_selection_at_the_call_site() -> Result<()> {
        let fixture = Fixture::new()?;
        let root = fixture.pdk.0.join("deck.sp");
        let library = fixture.pdk.0.join("kit.lib");
        let body = "* corners\n.lib TT\n.param x=1\n.endl\n.lib SS\n.endl\n.end";
        fs::write(&library, body)?;
        fs::write(&root, "title\n.include kit.lib")?;
        let error = fixture.read_cards().err().unwrap().to_string();
        assert!(error.contains("deck.sp:2:"), "{error}");
        assert!(
            error.contains(&format!(
                ".lib \"{}\" TT",
                zams_api::clean_canonicalize(&library)?.display()
            )),
            "{error}"
        );
        fs::write(&root, "title\n.lib kit.lib tt")?;
        assert_eq!(fixture.read_cards()?.lines[0].text, ".param x=1");
        fs::write(&root, body)?;
        assert!(fixture.read_cards()?.lines.is_empty());

        fs::write(&root, "title\n.include kit.lib")?;
        for (contents, count) in [
            (String::new(), 0),
            (format!(".param common=2\n{body}"), 1),
            (format!(".include leaf.inc\n{body}"), 2),
            (format!(".control\nrun\n.endc\n{body}"), 1),
        ] {
            fs::write(&library, contents)?;
            for hits in [0, 1] {
                let cards = fixture.read_cards()?;
                assert_eq!(cards.preloaded.disk.hits, hits);
                assert_eq!(cards.lines.len(), count);
            }
        }
        Ok(())
    }

    #[test]
    fn cache_hit_validates_continued_include_against_its_source() -> Result<()> {
        let fixture = Fixture::new()?;
        fs::write(
            fixture.pdk.0.join("mid.inc"),
            ".include\n* comment\n+ .//leaf.inc // models",
        )?;
        assert_eq!(fixture.load()?, (0, 0.4f64.to_bits()));
        assert_eq!(fixture.load()?, (1, 0.4f64.to_bits()));
        Ok(())
    }

    #[test]
    fn cache_hit_replays_selected_tree_and_bin_index() -> Result<()> {
        let fixture = Fixture::new()?;
        assert_eq!(fixture.load()?, (0, 0.4f64.to_bits()));
        assert_eq!(fixture.load()?, (1, 0.4f64.to_bits()));
        assert_eq!(fs::read_dir(&fixture.pdk.0)?.count(), 4);
        assert_eq!(fs::read_dir(&fixture.cache.0)?.count(), 2);
        Ok(())
    }

    #[test]
    fn hit_replays_validated_targets_without_reopening_paths() -> Result<()> {
        let fixture = Fixture::new()?;
        fixture.load()?;
        let mut cache = CardCache::default();
        cache
            .disk
            .directory
            .set(Some(fixture.cache.0.clone()))
            .unwrap();
        let root = (
            zams_api::clean_canonicalize(&fixture.pdk.0.join("kit.lib"))?,
            Some("tt".into()),
        );
        cache.source(&root.0)?;
        cache.restore(&root, Invocation::default()).unwrap();
        let parsed = cache.sections[&root].clone();
        fs::remove_file(fixture.pdk.0.join("mid.inc"))?;
        fs::remove_file(fixture.pdk.0.join("leaf.inc"))?;
        let mut cards = Cards::default();
        cards.append(&parsed, &mut vec![root], &mut cache, None)?;
        assert_eq!(cards.lines.len(), 2);
        assert_eq!(cache.bins.len(), 2);
        // A fresh load must validate the paths again.
        assert!(fixture
            .load()
            .unwrap_err()
            .to_string()
            .contains("cannot open include mid.inc"));
        Ok(())
    }

    #[test]
    fn checksummed_tree_with_a_different_eager_edge_is_a_repairable_miss() -> Result<()> {
        let fixture = Fixture::new()?;
        let cards = fixture.read_cards()?;
        let disk = &cards.preloaded.disk;
        let root = (
            zams_api::clean_canonicalize(&fixture.pdk.0.join("kit.lib"))?,
            Some("tt".into()),
        );
        let key = disk.identity(&root, cards.invocation).unwrap();
        let (_, tree_key) = disk.read(&key, "deps").unwrap();
        let (mut tree, _) = disk.read(&tree_key, "tree").unwrap();
        let name = b"leaf.inc";
        let offset = tree.windows(name.len()).position(|s| s == name).unwrap();
        tree[offset..offset + name.len()].copy_from_slice(b"gone.inc");
        disk.write(&tree_key, "tree", Encoder(tree)).unwrap();
        assert_eq!(fixture.load()?, (0, 0.4f64.to_bits()));
        assert_eq!(fixture.load()?, (1, 0.4f64.to_bits()));
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn repeated_eager_aliases_are_validated_individually_and_replayed_in_order() -> Result<()> {
        use std::os::unix::fs::symlink;
        let fixture = Fixture::new()?;
        let dir = &fixture.pdk.0;
        fs::write(
            dir.join("mid.inc"),
            ".include a.inc\n.include b.inc\n.include a.inc",
        )?;
        fs::write(dir.join("one.inc"), ".param x=1")?;
        fs::write(dir.join("two.inc"), ".param x=2")?;
        symlink("one.inc", dir.join("a.inc"))?;
        symlink("one.inc", dir.join("b.inc"))?;
        for middle in [".param x=1", ".param x=2"] {
            if middle == ".param x=2" {
                fs::remove_file(dir.join("b.inc"))?;
                symlink("two.inc", dir.join("b.inc"))?;
            }
            for hits in [0, 1] {
                let cards = fixture.read_cards()?;
                assert_eq!(cards.preloaded.disk.hits, hits);
                let lines: Vec<_> = cards
                    .lines
                    .iter()
                    .take(3)
                    .map(|l| l.text.as_str())
                    .collect();
                assert_eq!(lines, [".param x=1", middle, ".param x=1"]);
            }
        }
        Ok(())
    }

    #[test]
    fn racing_writers_publish_complete_trees_with_deferred_actions() -> Result<()> {
        let fixture = Fixture::new()?;
        fs::write(
            fixture.pdk.0.join("mid.inc"),
            ".if 0\n.include absent.inc\n.endif\n.include leaf.inc\n.control\nrun\n.endc",
        )?;
        let start = std::sync::Barrier::new(4);
        std::thread::scope(|scope| {
            for _ in 0..4 {
                scope.spawn(|| {
                    start.wait();
                    assert_eq!(fixture.load().unwrap().1, 0.4f64.to_bits());
                });
            }
        });
        assert_eq!(fixture.load()?, (1, 0.4f64.to_bits()));
        assert_eq!(fs::read_dir(&fixture.cache.0)?.count(), 2);
        Ok(())
    }

    #[test]
    fn transitive_include_invalidates_even_at_same_size_and_mtime() -> Result<()> {
        let fixture = Fixture::new()?;
        fixture.load()?;
        let leaf = fixture.pdk.0.join("leaf.inc");
        let modified = leaf.metadata()?.modified()?;
        fs::write(
            &leaf,
            fs::read_to_string(&leaf)?.replace("vth0=.4", "vth0=.7"),
        )?;
        fs::File::options()
            .write(true)
            .open(&leaf)?
            .set_modified(modified)?;
        assert_eq!(fixture.load()?, (0, 0.7f64.to_bits()));
        assert_eq!(fixture.load()?, (1, 0.7f64.to_bits()));
        fs::remove_file(leaf)?;
        assert!(fixture
            .load()
            .unwrap_err()
            .to_string()
            .contains("cannot open include leaf.inc"));
        Ok(())
    }

    #[test]
    fn read_only_directory_falls_back_to_the_source() -> Result<()> {
        let fixture = Fixture::new()?;
        fixture.load()?;
        let dir = &fixture.cache.0;
        let original = fs::metadata(dir)?.permissions();
        let mut mode = original.clone();
        mode.set_readonly(true);
        fs::set_permissions(dir, mode)?;
        let result = fixture.load();
        fs::set_permissions(dir, original)?;
        assert_eq!(result?, (0, 0.4f64.to_bits()));
        Ok(())
    }

    #[test]
    fn corrupt_tree_or_manifest_falls_back_then_repairs() -> Result<()> {
        let fixture = Fixture::new()?;
        fixture.load()?;
        for ext in ["tree", "deps"] {
            let path = fs::read_dir(&fixture.cache.0)?
                .map(|e| e.unwrap().path())
                .find(|p| p.extension().unwrap() == ext)
                .unwrap();
            let mut data = fs::read(&path)?;
            data[70] ^= 1;
            fs::write(&path, data)?;
            assert_eq!(fixture.load()?, (0, 0.4f64.to_bits()));
            assert_eq!(fixture.load()?, (1, 0.4f64.to_bits()));
            fs::write(&path, b"short")?;
            assert_eq!(fixture.load()?, (0, 0.4f64.to_bits()));
        }
        Ok(())
    }
}
