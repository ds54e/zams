//! A small edge manifest locates an immutable, content-addressed syntax tree.
//! Only eager includes belong to this tree. A guarded include starts its own
//! tree if selected, so inactive branches never require filesystem access.
use super::*;
use crate::compile::digest;
use std::io::Write;
use std::sync::OnceLock;

// v5 recorded only the first run position and discarded bare run commands.
const SCHEMA: &[u8] = b"zams-spice-cards-v6";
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
    }

    fn open_directory(dir: PathBuf) -> Option<PathBuf> {
        fs::create_dir_all(&dir).ok()?;
        let meta = dir.symlink_metadata().ok()?;
        (meta.is_dir() && !meta.permissions().readonly()).then_some(dir)
    }

    fn identity(&self, target: &IncludeTarget) -> Option<String> {
        let mut key = Encoder(SCHEMA.to_vec());
        key.string(target.0.to_str()?);
        key.string(target.1.as_deref().unwrap_or_default());
        key.string(self.hashes.get(&target.0)?);
        digest(&key.0[..]).ok()
    }

    fn read(&self, key: &str, ext: &str) -> Option<Vec<u8>> {
        let path = self.directory()?.join(format!("{key}.{ext}"));
        let meta = path.symlink_metadata().ok()?;
        if !meta.is_file() || meta.len() > MAX_BYTES {
            return None;
        }
        let mut data = fs::read(path).ok()?;
        let len = data.len().checked_sub(64)?;
        // Bind the checksum to the lookup key as well as the payload, so
        // even a complete entry copied from another key is a miss.
        if len < 64
            || data.get(..64)? != key.as_bytes()
            || digest(&data[..len]).ok()?.as_bytes() != &data[len..]
        {
            return None;
        }
        data.truncate(len);
        Some(data)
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
        fs::rename(path, dir.join(format!("{key}.{ext}"))).ok()
    }
}

impl CardCache {
    pub(super) fn restore(&mut self, root: &IncludeTarget) -> Option<()> {
        let root_key = self.disk.identity(root)?;
        let manifest = self.disk.read(&root_key, "deps")?;
        let mut edges = Decoder(&manifest[64..]);
        let mut targets = vec![root.clone()];
        let mut seen = BTreeSet::from([root.clone()]);
        while !edges.0.is_empty() {
            let parent = targets.get(edges.number()?)?;
            let origin = SourceLine {
                file: parent.0.as_path().into(),
                line: edges.number()?,
            };
            let child = Include::resolve(edges.string()?, &origin).ok()?.target;
            self.source(&child.0).ok()?;
            if self.disk.identity(&child)? != edges.string()? {
                return None;
            }
            if seen.insert(child.clone()) {
                targets.push(child);
            }
        }
        let key = digest(&manifest[..]).ok()?;
        let tree = self.disk.read(&key, "tree")?;
        let mut input = Decoder(&tree[64..]);
        let mut parsed = BTreeMap::new();
        for target in targets {
            let cards = ParsedCards::decode(&mut input, &target.0, self.sources.get(&target.0)?)?;
            parsed.insert(target, Arc::new(cards));
        }
        if !input.0.is_empty() {
            return None;
        }
        // Never expose partially decoded sections to the ordinary reader.
        self.sections.extend(parsed);
        #[cfg(test)]
        {
            self.disk.hits += 1;
        }
        Some(())
    }

    pub(super) fn publish(&self, root: &IncludeTarget) -> Option<()> {
        self.disk.directory()?;
        let root_key = self.disk.identity(root)?;
        let mut manifest = Encoder(root_key.as_bytes().to_vec());
        let mut targets = vec![root.clone()];
        let mut seen = BTreeSet::from([root.clone()]);
        let mut index = 0;
        while index < targets.len() {
            let parsed = self.sections.get(&targets[index])?;
            for (_, action) in &parsed.actions {
                if let Action::Include(raw, origin) = action {
                    let child = Include::resolve(raw, origin).ok()?.target;
                    // Record every edge, even two symlinks that currently
                    // resolve to one file. Either can be retargeted later.
                    manifest.number(index);
                    manifest.number(origin.line);
                    manifest.string(raw);
                    manifest.string(&self.disk.identity(&child)?);
                    if seen.insert(child.clone()) {
                        targets.push(child);
                    }
                }
            }
            index += 1;
        }
        let key = digest(&manifest.0[..]).ok()?;
        let mut tree = Encoder(key.as_bytes().to_vec());
        for target in targets {
            self.sections.get(&target)?.encode(&mut tree)?;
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
            if let Some(card) = self.bins.get(&(origin.file.clone(), origin.line)) {
                out.number(1);
                card.encode(out)?;
            } else {
                out.number(0);
            }
        }
        bins::encode_geometry(&self.bins, out);
        out.number(self.actions.len());
        for (index, action) in &self.actions {
            out.number(*index);
            match action {
                Action::Include(raw, source) => {
                    out.number(0);
                    out.number(source.line);
                    out.string(raw);
                }
                Action::Deferred((_, line)) => {
                    out.number(1);
                    out.number(*line);
                }
                Action::Control(block, guarded) => {
                    out.number(2);
                    out.number(*guarded as usize);
                    out.number(block.first_run.map_or(0, |i| i + 1));
                    out.number(block.cards.len());
                    for (text, source) in &block.cards {
                        out.number(source.line);
                        out.string(text);
                    }
                }
            }
        }
        Some(())
    }

    fn decode(input: &mut Decoder, path: &Path, src: &Arc<String>) -> Option<Self> {
        let file: Arc<Path> = path.into();
        let origin = |line: usize| {
            (line > 0 && line <= src.len()).then(|| SourceLine {
                file: file.clone(),
                line,
            })
        };
        let section = input.string()?;
        let mut parsed = Self {
            first_section: (!section.is_empty()).then(|| section.to_owned()),
            ..Self::default()
        };
        for _ in 0..input.number()? {
            let source = origin(input.number()?)?;
            let site = (file.clone(), source.line);
            let line = SpiceLine {
                source: Some(source),
                text: input.string()?.into(),
            };
            if input.boolean()? {
                let card = bins::Card::decode(input, src, &line)?;
                parsed.bins.insert(site, card);
            }
            parsed.lines.push(line);
        }
        bins::decode_geometry(&parsed.bins, input)?;
        let mut previous = 0;
        for _ in 0..input.number()? {
            let index = input.number()?;
            if index < previous || index > parsed.lines.len() {
                return None;
            }
            previous = index;
            let action = match input.number()? {
                0 => {
                    let source = origin(input.number()?)?;
                    Action::Include(input.string()?.into(), source)
                }
                1 => Action::Deferred((file.clone(), origin(input.number()?)?.line)),
                2 => {
                    let guarded = input.boolean()?;
                    let first_run = input.number()?.checked_sub(1);
                    let count = input.number()?;
                    if first_run.is_some_and(|i| i >= count) {
                        return None;
                    }
                    let mut cards = Vec::new();
                    for _ in 0..count {
                        let source = origin(input.number()?)?;
                        cards.push((input.string()?.into(), source));
                    }
                    Action::Control(ControlBlock { cards, first_run }, guarded)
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
            cards.read_root(&self.pdk.0.join("deck.sp").canonicalize()?, &mut cache)?;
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
        let path = fixture.pdk.0.join("kit.lib").canonicalize()?;
        let hash = digest(&fs::read(&path)?[..])?;
        let cards = fixture.read_cards()?;
        let disk = &cards.preloaded.disk;
        let key = disk.identity(&(path.clone(), Some("tt".into()))).unwrap();
        for schema in [
            b"zams-spice-cards-v2",
            b"zams-spice-cards-v3",
            b"zams-spice-cards-v4",
            b"zams-spice-cards-v5",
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
                library.canonicalize()?.display()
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
    fn cache_hit_replays_selected_tree_and_bin_index() -> Result<()> {
        let fixture = Fixture::new()?;
        assert_eq!(fixture.load()?, (0, 0.4f64.to_bits()));
        assert_eq!(fixture.load()?, (1, 0.4f64.to_bits()));
        assert_eq!(fs::read_dir(&fixture.pdk.0)?.count(), 4);
        assert_eq!(fs::read_dir(&fixture.cache.0)?.count(), 2);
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
