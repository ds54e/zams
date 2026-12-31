use super::*;
use zams_cli::pdk_install::{hex, sha256_bytes};

#[derive(Default)]
pub(super) struct Snapshot {
    pub grids: Grids,
    pub noise_grid: Vec<f64>,
    pub points: Vec<Location>,
}
#[derive(Default, PartialEq)]
pub(super) struct Location {
    pub corner: String,
    pub temperature: f64,
    // Keep the last DC sample out of the cross-test join key.
    pub probe_temp: Option<f64>,
    pub overrides: Flags,
    pub files: Vec<(PathBuf, String)>,
    pub sv_sha256: Option<String>,
    pub libraries: usize,
}

fn join(src: impl Iterator<Item = String>) -> String {
    src.collect::<Vec<_>>().join(",")
}
impl Location {
    pub fn coordinate(&self) -> String {
        let sets = join(
            self.overrides
                .iter()
                .map(|(k, v)| format!("{}:{}", quoted(k), quoted(v))),
        );
        format!(
            r#"{{"corner":{},"temp":{},"sets":{{{sets}}}}}"#,
            quoted(&self.corner),
            self.temperature
        )
    }
    fn json(&self) -> String {
        let files = join(self.files.iter().map(|(p, h)| {
            format!(
                r#"{{"path":{},"sha256":"{h}"}}"#,
                quoted(&p.to_string_lossy())
            )
        }));
        let probe = self
            .probe_temp
            .map_or_else(String::new, |v| format!(r#","probe_temp":{v}"#));
        let sv = self.sv_sha256.as_ref().map_or_else(String::new, |hash| {
            format!(r#","sv_sha256":{}"#, quoted(hash))
        });
        format!(
            r#"{{"coordinate":{}{probe},"files":[{files}]{sv},"libraries":{}}}"#,
            self.coordinate(),
            self.libraries
        )
    }
    fn parse(j: &mut Json) -> Result<Self> {
        let mut p = Self::default();
        j.object(|key, j| {
            match key {
                "coordinate" => j.object(|k, j| {
                    match k {
                        "corner" => p.corner = j.string()?,
                        "temp" => p.temperature = j.finite()?,
                        "sets" => j.object(|k, j| {
                            p.overrides.insert(k.into(), j.string()?);
                            Ok(())
                        })?,
                        _ => return Err("unknown coordinate".into()),
                    }
                    Ok(())
                })?,
                "probe_temp" => p.probe_temp = Some(j.finite()?),
                "sv_sha256" => p.sv_sha256 = Some(j.string()?),
                "libraries" => p.libraries = j.number()?.parse()?,
                "files" => {
                    p.files = j.array(|j| {
                        let (mut path, mut hash) = (PathBuf::new(), String::new());
                        j.object(|k, j| {
                            match k {
                                "path" => path = j.string()?.into(),
                                "sha256" => hash = j.string()?,
                                _ => return Err("unknown input field".into()),
                            }
                            Ok(())
                        })?;
                        Ok((path, hash))
                    })?
                }
                _ => return Err("unknown study point field".into()),
            }
            Ok(())
        })?;
        Ok(p)
    }
    fn verify(&self) -> Result<PointFingerprint> {
        let paths = self
            .files
            .iter()
            .map(|(p, _)| p.clone())
            .collect::<Vec<_>>();
        let (files, libraries) = paths.split_at(
            paths
                .len()
                .checked_sub(self.libraries)
                .ok_or("invalid library count")?,
        );
        let fp = PointFingerprint::compute(
            files,
            libraries,
            &self.corner,
            self.temperature,
            &self.overrides,
        )?;
        if fp.input_hashes() != self.files {
            return Err(format!("study input changed for corner {}", self.corner).into());
        }
        Ok(fp)
    }
}
pub(super) type Parameters = BTreeMap<String, Vec<f64>>;

// Resolve by physical coordinates, never by ledger append order. Include the
// padded tail because the campaign writes and reuses complete chunks.
pub(super) fn parameters(
    s: &Study,
    t: &Test,
    point: &Location,
    snapshots: &[Snapshot],
    maps: &[BTreeMap<String, usize>],
    readers: &[LedgerReader],
) -> Result<Parameters> {
    let mut params = Parameters::new();
    if t.params.is_empty() {
        return Ok(params);
    }
    let key = point.coordinate();
    for (name, b) in &t.params {
        let i = s
            .tests
            .iter()
            .position(|u| u.name == b.from_test)
            .ok_or("unknown from_test")?;
        let p = maps[i][&key];
        let mut values = Vec::new();
        for run in 0..s.runs.next_multiple_of(CHUNK_TRIALS as u64) {
            let trial = stored(&readers[i], p, run).map_err(|_| {
                std::io::Error::new(std::io::ErrorKind::UnexpectedEof, "missing from_test trial")
            })?;
            let results = reduce::evaluate(&s.tests[i], &snapshots[i], trial)?;
            values.push(results.get(b.calc.as_str()).copied().unwrap_or(f64::NAN));
        }
        params.insert(name.clone(), values);
    }
    Ok(params)
}

impl Snapshot {
    pub fn capture_grid<'a>(&'a self, c: &'a Capture, solved: &'a [f64]) -> &'a [f64] {
        match c.kind.as_str() {
            "psd" if !c.grid.is_empty() => &c.grid,
            "psd" if !self.noise_grid.is_empty() => &self.noise_grid,
            // Older locks without a separate .noise sweep used the solved grid.
            _ => solved,
        }
    }

    pub fn verify(&self) -> Result<Vec<PointFingerprint>> {
        self.points.iter().map(Location::verify).collect()
    }
    pub fn fingerprint(
        &self,
        s: &Study,
        t: &Test,
        params: &[Parameters],
    ) -> Result<CampaignFingerprint> {
        let width = t.validate_grids(self)?;
        let mut settings = std::collections::BTreeMap::<String, String>::new();
        // The point digest covers file contents and effective corner values.
        // Bind the recipe too, independently of scheduling and report limits.
        let mut solver_flags = t.options.clone();
        solver_flags.insert("--netlist".into(), t.netlist.clone());
        solver_flags.insert("--threads".into(), "1".into());
        settings.insert("solver_policy".into(), "SOLVPOL2".into());
        settings.insert("simulator_version".into(), env!("CARGO_PKG_VERSION").into());
        settings.insert("corners".into(), format!("{:?}", s.corners));
        settings.insert("temps".into(), format!("{:?}", s.temps));
        settings.insert("sets".into(), format!("{:?}", s.sets));
        if t.analysis == "cosim" {
            let hashes = join(self.points.iter().filter_map(|p| p.sv_sha256.clone()));
            if !hashes.is_empty() {
                settings.insert("sv_sha256".into(), hex(&sha256_bytes(hashes.as_bytes())));
            }
            settings.insert(
                "sv_backend".into(),
                format!("{:?}", solver_flags.get("--digital-backend")),
            );
        }
        settings.insert("capture".into(), format!("{:?}", t.capture));
        settings.insert("grid".into(), format!("{:?}", self.grids));
        settings.insert("dut".into(), s.dut.clone());
        if !t.params.is_empty() {
            for (name, b) in &t.params {
                settings.insert(
                    format!("from_test.{name}"),
                    format!("{b:?} {:?}", b.calculator(s)),
                );
            }
            // Bind each point to the exact binary64 inputs used by every trial.
            let mut hashes = Vec::new();
            for point in params {
                for values in point.values() {
                    let bytes = values
                        .iter()
                        .flat_map(|x| x.to_le_bytes())
                        .collect::<Vec<_>>();
                    hashes.extend(sha256_bytes(&bytes));
                }
            }
            settings.insert("from_test_sha256".into(), hex(&sha256_bytes(&hashes)));
        }
        Ok(CampaignFingerprint {
            binary_identity: binary_identity()?.into(),
            analysis_kind: t.analysis.clone(),
            solver_flags,
            settings,
            base_seed: s.seed,
            variation_mode: s.variation.clone(),
            metric_names: (0..width).map(|i| format!("word{i}")).collect(),
            start_mode: StartMode::Cold,
        })
    }
    fn json(&self) -> String {
        let points = join(self.points.iter().map(Location::json));
        let noise = if self.noise_grid.is_empty() {
            String::new()
        } else {
            format!(r#","noise_grid":{:?}"#, self.noise_grid)
        };
        format!(r#"{{"grids":{:?}{noise},"points":[{points}]}}"#, self.grids)
    }
    fn parse(j: &mut Json) -> Result<Self> {
        let mut snapshot = Self::default();
        j.object(|k, j| {
            match k {
                "grids" => snapshot.grids = j.array(|j| j.array(|j| j.finite()))?,
                "noise_grid" => snapshot.noise_grid = j.array(|j| j.finite())?,
                "points" => snapshot.points = j.array(Location::parse)?,
                _ => return Err("unknown locked test field".into()),
            }
            Ok(())
        })?;
        Ok(snapshot)
    }
}

// Maps from physical coordinates to local ledger indices. Run ordinal is
// the final component of the join, never derived from append order.
pub(super) fn coordinates(snapshots: &[Snapshot]) -> Result<Vec<BTreeMap<String, usize>>> {
    let mut maps = Vec::<BTreeMap<String, usize>>::new();
    for snapshot in snapshots {
        let map: BTreeMap<_, _> = snapshot
            .points
            .iter()
            .enumerate()
            .map(|(i, p)| (p.coordinate(), i))
            .collect();
        if map.is_empty()
            || map.len() != snapshot.points.len()
            || maps.first().is_some_and(|m| !m.keys().eq(map.keys()))
        {
            return Err("duplicate or mismatched study coordinates".into());
        }
        maps.push(map);
    }
    Ok(maps)
}

fn lock_data(path: &Path, src: &str, snapshots: &[Snapshot]) -> String {
    let tests = join(snapshots.iter().map(Snapshot::json));
    format!(
        r#""path":{},"manifest":{},"tests":[{tests}]"#,
        quoted(&path.to_string_lossy()),
        quoted(src)
    )
}
// The complete lock file, or an error if it could not be read back.
pub(super) fn lock(path: &Path, src: &str, snapshots: &[Snapshot]) -> Result<String> {
    let data = lock_data(path, src, snapshots);
    let digest = hex(&sha256_bytes(data.as_bytes()));
    let lock = format!(r#"{{"schema":"zams.study.lock/1","sha256":"{digest}",{data}}}"#);
    crate::source_text::check_data_size("study.lock.json", lock.len())
        .map_err(crate::outcome::output)?;
    Ok(lock)
}
pub(super) fn save(dir: &Path, path: &Path, src: &str, snapshots: &[Snapshot]) -> Result<()> {
    let lock = lock(path, src, snapshots)?;
    zams_cli::publish::write_atomic_synced(&dir.join("study.lock.json"), lock.as_bytes())
        .map_err(crate::outcome::output)
}

pub(super) fn read(dir: &Path) -> Result<(PathBuf, Study, Vec<Snapshot>)> {
    let text = crate::source_text::read_input_text(
        &dir.join("study.lock.json"),
        crate::source_text::MAX_DATA_BYTES,
    )?;
    let mut j = Json::new(&text, "study lock");
    let (mut path, mut src, mut digest, mut schema) =
        (PathBuf::new(), String::new(), String::new(), String::new());
    let mut snapshots = vec![];
    j.object(|k, j| {
        match k {
            "schema" => schema = j.string()?,
            "path" => path = j.string()?.into(),
            "manifest" => src = j.string()?,
            "sha256" => digest = j.string()?,
            "tests" => snapshots = j.array(Snapshot::parse)?,
            _ => return Err("unknown study lock key".into()),
        }
        Ok(())
    })?;
    if schema != "zams.study.lock/1"
        || !j.rest().is_empty()
        || digest != hex(&sha256_bytes(lock_data(&path, &src, &snapshots).as_bytes()))
    {
        return Err("study lock integrity mismatch".into());
    }
    let s = Study::parse(&src)?;
    if snapshots.len() != s.tests.len() {
        return Err("study lock test count mismatch".into());
    }
    coordinates(&snapshots)?;
    Ok((path, s, snapshots))
}

pub(super) fn readers(dir: &Path, s: &Study, snapshots: &[Snapshot]) -> Result<Vec<LedgerReader>> {
    // Hash every dependency before touching even the first campaign.
    let points = snapshots
        .iter()
        .map(Snapshot::verify)
        .collect::<Result<Vec<_>>>()?;
    let maps = coordinates(snapshots)?;
    let mut readers = vec![];
    for ((test, snapshot), points) in s.tests.iter().zip(snapshots).zip(points) {
        let params = snapshot
            .points
            .iter()
            .map(|point| parameters(s, test, point, snapshots, &maps, &readers))
            .collect::<Result<Vec<_>>>()?;
        let fp = snapshot.fingerprint(s, test, &params)?;
        let path = dir.join("tests").join(&test.name);
        readers.push(LedgerReader::read_only(&path, &fp, &points)?);
    }
    Ok(readers)
}

// Only skip campaign recovery if every requested chunk is present. A
// changed input, missing campaign or torn tail needs the normal resume path.
pub(super) fn complete_readers(
    dir: &Path,
    s: &Study,
    snapshots: &[Snapshot],
) -> Result<Option<Vec<LedgerReader>>> {
    // A different working directory, include search or selected peer can
    // change the active files while every previously locked file still exists.
    // Rediscover them before allowing the campaign to reuse matching chunks.
    if s.tests.iter().any(|t| t.analysis == "cosim") {
        return Ok(None);
    }
    let readers = match readers(dir, s, snapshots) {
        Ok(readers) => readers,
        Err(e) if e.is::<CampaignError>() || e.is::<std::io::Error>() => return Ok(None),
        Err(_) if snapshots.iter().any(|snapshot| snapshot.verify().is_err()) => return Ok(None),
        Err(e) => return Err(e),
    };
    let chunks = s.runs.div_ceil(CHUNK_TRIALS as u64) as u32;
    for (reader, snapshot) in readers.iter().zip(snapshots) {
        for point in 0..snapshot.points.len() {
            if !reader
                .point_chunks(point as u32)
                .take(chunks as usize)
                .eq(0..chunks)
            {
                return Ok(None);
            }
        }
    }
    Ok(Some(readers))
}
