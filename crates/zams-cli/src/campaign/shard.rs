//! A shard owns complete PVT points. Keep the full ordered manifest and the
//! original ledger keys so neither scheduling nor merging can renumber a draw.
//! Only shard.json marks a completed capture. Merge never loads a deck.
use super::{report::Case, *};
use crate::{
    campaign::manifest,
    cosim_config::reader::Json,
    machine::{array, object},
    outcome,
    pdk_install::{hex, sha256_bytes},
    quoted, quoted_list, source_text, Exit,
};
use std::fs;
use zams_solve::high_sigma::{Proposal, Reason};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Shard {
    index: usize,
    count: usize,
}

fn sha(text: &str) -> String {
    hex(&sha256_bytes(text.as_bytes()))
}

impl Recipe {
    fn fields(&self) -> String {
        // The CLI requires a positive --rank-top-k, so zero denotes omission.
        format!(
            r#""runs":{},"specs":[{}],"rank_top_k":{}"#,
            self.runs,
            quoted_list(&self.specs),
            self.top.unwrap_or(0)
        )
    }

    // Ordinary resume deliberately allows changing the budget and specs.
    // A merge must instead bind both, plus the *whole* ordered matrix.
    fn fingerprint(&self, fp: &CampaignFingerprint, points: &[PointFingerprint]) -> String {
        sha(&format!(
            "zams.campaign.shard/1\n{}\n{}",
            manifest(fp, points),
            self.fields()
        ))
    }
}

impl Shard {
    pub(super) fn parse(text: &str) -> Result<Self> {
        let invalid = || {
            Exit::Usage.error(format!(
                "invalid --shard {text:?}: expected K/M with integers 1 <= K <= M"
            ))
        };
        let (k, m) = text.split_once('/').ok_or_else(invalid)?;
        if !k.bytes().chain(m.bytes()).all(|b| b.is_ascii_digit()) {
            return Err(invalid());
        }
        let index = k.parse().map_err(|_| invalid())?;
        let count = m.parse().map_err(|_| invalid())?;
        if index == 0 || index > count {
            return Err(invalid());
        }
        Ok(Self { index, count })
    }

    pub(super) fn contains(self, point: usize) -> bool {
        point % self.count == self.index - 1
    }

    fn indices(self, total: usize) -> impl Iterator<Item = usize> {
        (self.index - 1..total).step_by(self.count)
    }

    fn lock(self, fp: &mut CampaignFingerprint, digest: String) {
        fp.settings
            .insert("shard".into(), format!("{}/{}", self.index, self.count));
        fp.settings.insert("campaign_fingerprint".into(), digest);
    }

    fn checksum(self, digest: &str, cases: &str) -> String {
        sha(&format!("{digest} {}/{} {cases}", self.index, self.count))
    }

    pub(super) fn bind(
        self,
        fp: &mut CampaignFingerprint,
        points: &[PointFingerprint],
        recipe: &Recipe,
    ) {
        self.lock(fp, recipe.fingerprint(fp, points));
    }

    pub(super) fn publish(
        self,
        dir: &Path,
        mut ledger: Campaign,
        points: &[Point],
        fp: &CampaignFingerprint,
        recipe: &Recipe,
        rule: Option<&stop::Rule>,
    ) -> Result<()> {
        let total = points.len();
        let indices: Vec<_> = self.indices(total).collect();
        let prefixes = match (recipe.top, rule) {
            (Some(_), Some(rule)) => rule.prefixes(total).collect(),
            _ => vec![recipe.runs],
        };
        let cases = indices
            .iter()
            .map(|&i| {
                capture(
                    &points[i],
                    i as u32,
                    ledger.reader(),
                    &fp.metric_names,
                    recipe.top,
                    &prefixes,
                )
            })
            .collect::<Result<Vec<_>>>()?;
        let cases = format!("[{}]", cases.join(","));
        let doc = format!(
            concat!(
                r#"{{"schema":"zams.campaign.shard/1","shard_index":{},"shard_count":{},"total_cases":{},"global_case_indices":{:?},"#,
                r#""campaign_fingerprint":"{}",{},"cases_sha256":"{}","cases":{}}}"#
            ),
            self.index,
            self.count,
            total,
            indices,
            fp.settings["campaign_fingerprint"],
            recipe.fields(),
            self.checksum(&fp.settings["campaign_fingerprint"], &cases),
            cases
        );
        source_text::check_data_size("shard.json", doc.len()).map_err(outcome::output)?;
        ledger.flush().map_err(outcome::output)?;
        ledger.verify_inputs_unchanged()?;
        crate::publish::write_atomic_synced(&dir.join("shard.json"), doc.as_bytes())
            .map_err(outcome::output)?;
        record_artifacts(&ledger, &["shard.json"])?;
        ledger.close().map_err(outcome::output)?;
        if outcome::json() {
            writeln!(outcome::stdout(), "{doc}")?;
        }
        Ok(())
    }
}

// Capture the only report inputs that require access to a live deck. Keep
// override tokens verbatim and use round-tripping binary64 for the proposal.
fn capture(
    point: &Point,
    i: u32,
    reader: &LedgerReader,
    metrics: &[String],
    top: Option<u64>,
    prefixes: &[u64],
) -> Result<String> {
    let (corner, temp, overrides) = point.coordinates();
    let axes = overrides
        .iter()
        .map(|(k, v)| format!("{}:{v}", quoted(k)))
        .collect::<Vec<_>>()
        .join(",");
    let mut fields = format!(
        r#""corner":{},"temperature":{temp},"overrides":{{{axes}}}"#,
        quoted(corner)
    );
    if let Some(s) = &point.sampling {
        let proposal = &s.proposal;
        let veto = proposal.veto.map_or("", Reason::label);
        fields.push_str(&format!(
            r#","dimension":{},"centers":{:?},"veto":"{veto}""#,
            s.keys.len(),
            proposal.centers
        ));
    }
    if let Some(top) = top {
        // The global stopping look is unknown until merge. The same adjoint
        // comparison must be available for each possible prefix.
        let mut looks = Vec::new();
        for &runs in prefixes {
            let mut ranks = Vec::new();
            for (column, name) in metrics.iter().enumerate() {
                let mut values: Vec<_> = reader
                    .point_chunks(i)
                    .flat_map(|id| reader.chunk(i, id).unwrap())
                    .take(runs as usize)
                    .filter_map(|t| t.metric_bits.get(column).copied().map(f64::from_bits))
                    .filter(|v| v.is_finite())
                    .collect();
                let sigma = super::super::mc::summary::statistics(&mut values)[1];
                ranks.push(point.rank(name, column, sigma, values.len(), top as usize, runs)?);
            }
            looks.push(format!(r#""{runs}":[{}]"#, ranks.join(",")));
        }
        fields.push_str(&format!(r#","rankings":{{{}}}"#, looks.join(",")));
    }
    Ok(format!("{{{fields}}}"))
}

struct StoredCase {
    corner: String,
    temperature: f64,
    overrides: Flags,
    proposal: Option<Proposal>,
    ranks: BTreeMap<u64, Vec<String>>,
}

impl Case for StoredCase {
    fn coordinates(&self) -> (&str, f64, &Flags) {
        (&self.corner, self.temperature, &self.overrides)
    }
    fn proposal(&self) -> Option<&Proposal> {
        self.proposal.as_ref()
    }
    fn rank(
        &self,
        _: &str,
        column: usize,
        _: Option<f64>,
        _: usize,
        _: usize,
        runs: u64,
    ) -> Result<String> {
        self.ranks
            .get(&runs)
            .and_then(|r| r.get(column))
            .cloned()
            .ok_or_else(|| "missing shard ranking".into())
    }
}

type Fields<'a> = BTreeMap<String, &'a str>;

fn field<'a>(fields: &Fields<'a>, name: &str) -> Result<&'a str> {
    fields
        .get(name)
        .copied()
        .ok_or_else(|| format!("missing shard field {name}").into())
}

fn string(fields: &Fields, name: &str) -> Result<String> {
    Json::new(field(fields, name)?, "shard").string()
}

fn strings(fields: &Fields, name: &str) -> Result<Vec<String>> {
    Json::new(field(fields, name)?, "shard").array(|j| j.string())
}

fn proposal(fields: &Fields, seed: u64) -> Result<Proposal> {
    use Reason::*;
    let dimension = field(fields, "dimension")?.parse()?;
    crate::limits::points("proposal dimension", dimension)?;
    let mut p = Proposal::new(seed, dimension);
    p.centers =
        Json::new(field(fields, "centers")?, "shard centers").array(|j| j.array(|j| j.finite()))?;
    if p.centers.iter().any(|center| center.len() != dimension) {
        return Err("invalid shard proposal dimension".into());
    }
    let veto = string(fields, "veto")?;
    if !veto.is_empty() {
        let reasons = [
            NonMonotone,
            CurvedBoundary,
            LowEss,
            WideCi,
            NoGradient,
            UnmodeledRegion,
            SolverFailures,
            UnsupportedDistribution,
        ];
        p.veto = Some(
            reasons
                .into_iter()
                .find(|r| r.label() == veto)
                .ok_or("invalid shard proposal veto")?,
        );
    }
    Ok(p)
}

impl StoredCase {
    fn read(text: &str, fp: &CampaignFingerprint) -> Result<Self> {
        let fields = object(text)?;
        let mut overrides = Flags::new();
        Json::new(field(&fields, "overrides")?, "overrides").object(|key, j| {
            overrides.insert(key.into(), j.number()?.into());
            Ok(())
        })?;
        let mut ranks = BTreeMap::new();
        if let Some(looks) = fields.get("rankings") {
            for (n, rows) in object(looks)? {
                let rows = array(rows)?.into_iter().map(str::to_owned).collect();
                ranks.insert(n.parse()?, rows);
            }
        }
        Ok(Self {
            corner: string(&fields, "corner")?,
            temperature: Json::new(field(&fields, "temperature")?, "temperature").finite()?,
            overrides,
            proposal: is_high_sigma(fp)
                .then(|| proposal(&fields, fp.base_seed))
                .transpose()?,
            ranks,
        })
    }

    fn supported(&self) -> bool {
        !self
            .proposal
            .as_ref()
            .is_some_and(|p| p.veto == Some(Reason::UnsupportedDistribution))
    }
}

fn read(dir: &Path, name: &str) -> Result<String> {
    Ok(source_text::read_input_text(
        &dir.join(name),
        source_text::MAX_DATA_BYTES,
    )?)
}

struct Matrix {
    fp: CampaignFingerprint,
    points: Vec<PointFingerprint>,
    recipe: Recipe,
    digest: String,
}

impl Matrix {
    // Bootstrap from one manifest. Verify the canonical encoding, including
    // every solver setting and point digest, against *each* shard below.
    fn read(text: &str, recipe: Recipe) -> Result<Self> {
        let root = object(text)?;
        let data = object(field(&root, "campaign")?)?;
        let mut settings = Flags::new();
        Json::new(field(&data, "settings")?, "campaign settings").object(|key, j| {
            settings.insert(key.into(), j.string()?);
            Ok(())
        })?;
        settings.remove("shard");
        settings.remove("campaign_fingerprint");
        let fp = CampaignFingerprint {
            binary_identity: binary_identity()?.into(),
            analysis_kind: string(&data, "analysis_kind")?,
            solver_flags: BTreeMap::from([("threads".into(), "1".into())]),
            settings,
            base_seed: field(&data, "base_seed")?.parse()?,
            variation_mode: string(&data, "variation_mode")?,
            metric_names: strings(&data, "metric_names")?,
            start_mode: StartMode::Cold,
        };
        let points = strings(&root, "points")?
            .iter()
            .map(|h| PointFingerprint::from_snapshot(h))
            .collect::<crate::campaign::Result<Vec<_>>>()?;
        if points.is_empty() || recipe.runs == 0 {
            return Err("invalid shard matrix or trial count".into());
        }
        crate::limits::trials(points.len(), recipe.runs)?;
        let digest = recipe.fingerprint(&fp, &points);
        Ok(Self {
            fp,
            points,
            recipe,
            digest,
        })
    }
}

fn part_dir(path: PathBuf) -> Result<PathBuf> {
    if path.is_dir() {
        Ok(path)
    } else if path.file_name().is_some_and(|n| n == "shard.json") {
        Ok(path.parent().unwrap().to_owned())
    } else {
        Err(format!(
            "expected a shard directory or shard.json: {}",
            path.display()
        )
        .into())
    }
}

fn parts(paths: Vec<PathBuf>) -> Result<Vec<PathBuf>> {
    if let [root] = paths.as_slice() {
        if root.is_dir() && !root.join("shard.json").exists() {
            let mut dirs = Vec::new();
            for entry in fs::read_dir(root)? {
                let path = entry?.path();
                if path.join("shard.json").is_file() {
                    dirs.push(path);
                }
            }
            dirs.sort();
            if dirs.is_empty() {
                return Err("missing shard directories".into());
            }
            return Ok(dirs);
        }
    }
    paths.into_iter().map(part_dir).collect()
}

// Error reports can be published even when a sibling operand is invalid or
// the requested directory has no completed shards yet.
pub(crate) fn conflicts(paths: Vec<PathBuf>, reserved: impl Fn(&Path) -> bool) -> bool {
    if let [root] = paths.as_slice() {
        return reserved(root)
            || parts(paths).is_ok_and(|dirs| dirs.iter().any(|dir| reserved(dir)));
    }
    paths
        .into_iter()
        .filter_map(|path| part_dir(path).ok())
        .any(|dir| reserved(&dir))
}

pub(super) fn merge(mut args: Vec<String>, start: usize) -> Result<()> {
    let end = start
        + 1
        + args[start + 1..]
            .iter()
            .take_while(|a| !a.starts_with('-'))
            .count();
    let paths: Vec<_> = args.drain(start..end).skip(1).map(PathBuf::from).collect();
    if paths.is_empty() {
        return Err(
            "--merge-shards requires one or more shard directories or shard.json paths".into(),
        );
    }
    let flags = crate::parse_flags_with(args, &["--campaign", "--threads"], |_, _| false)?
        .ok_or("unexpected merge help")?;
    let threads = super::super::threads(&flags)?;
    if outcome::json() {
        outcome::report().threads = Some(threads);
    }
    outcome::phase(Exit::Input);
    let dirs = parts(paths)?;
    let (matrix, cases, reader) = collect(&dirs)?;
    reduce(
        matrix,
        cases,
        reader,
        flags.get("--campaign").map(Path::new),
    )
}

// Verify the whole set before producing checks, creating an output directory
// or writing any report. Memory use depends on received cases, never on M.
fn collect(dirs: &[PathBuf]) -> Result<(Matrix, Vec<StoredCase>, LedgerReader)> {
    let mut reader = LedgerReader::default();
    let mut cases = BTreeMap::new();
    let mut seen = BTreeSet::new();
    let mut matrix = None;
    let mut count = 0;
    for dir in dirs {
        let doc = read(dir, "shard.json")?;
        let fields = object(&doc)?;
        if string(&fields, "schema")? != "zams.campaign.shard/1" || fields.len() != 11 {
            return Err("invalid shard manifest".into());
        }
        let part = Shard {
            index: field(&fields, "shard_index")?.parse()?,
            count: field(&fields, "shard_count")?.parse()?,
        };
        if part.index == 0 || part.index > part.count {
            return Err("invalid shard_index or shard_count".into());
        }
        if count != 0 && count != part.count {
            return Err("mismatched shard_count".into());
        }
        count = part.count;
        if !seen.insert(part.index) {
            return Err(format!("duplicate shard {}/{count}", part.index).into());
        }
        let top = field(&fields, "rank_top_k")?.parse()?;
        let recipe = Recipe {
            runs: field(&fields, "runs")?.parse()?,
            specs: strings(&fields, "specs")?,
            top: (top != 0).then_some(top),
        };
        let text = read(dir, "campaign.json")?;
        let base = match &matrix {
            Some(m) => m,
            None => matrix.insert(Matrix::read(&text, recipe.clone())?),
        };
        let mut fp = base.fp.clone();
        part.lock(&mut fp, base.digest.clone());
        if recipe != base.recipe
            || string(&fields, "campaign_fingerprint")? != base.digest
            || text != manifest(&fp, &base.points)
        {
            return Err("mismatched campaign fingerprint or matrix".into());
        }
        let total = field(&fields, "total_cases")?.parse::<usize>()?;
        let indices = Json::new(field(&fields, "global_case_indices")?, "shard indices")
            .array(|j| Ok(j.number()?.parse::<usize>()?))?;
        if total != base.points.len() || !part.indices(total).eq(indices.iter().copied()) {
            return Err("overlapping or incorrect global_case_indices".into());
        }
        let data = field(&fields, "cases")?;
        let rows = array(data)?;
        if rows.len() != indices.len()
            || part.checksum(&base.digest, data) != string(&fields, "cases_sha256")?
        {
            return Err("incomplete or corrupt shard cases".into());
        }
        for (&i, row) in indices.iter().zip(rows) {
            if cases.insert(i, StoredCase::read(row, &fp)?).is_some() {
                return Err(format!("overlapping case index {i}").into());
            }
        }
        let chunks = recipe.runs.div_ceil(CHUNK_TRIALS as u64) as u32;
        let expected = indices
            .iter()
            .copied()
            .filter(|i| cases[i].supported())
            .flat_map(|i| (0..chunks).map(move |id| (i as u32, id)));
        reader.add_shard(dir, &fp, &base.points, expected)?;
    }
    if seen.len() != count {
        let missing = (1..=count).find(|i| !seen.contains(i)).unwrap();
        return Err(format!("missing shard {missing}/{count}").into());
    }
    let matrix = matrix.ok_or("missing shards")?;
    if !cases.keys().copied().eq(0..matrix.points.len()) {
        return Err("incomplete campaign matrix".into());
    }
    Ok((matrix, cases.into_values().collect(), reader))
}

fn reduce(
    matrix: Matrix,
    cases: Vec<StoredCase>,
    mut reader: LedgerReader,
    dir: Option<&Path>,
) -> Result<()> {
    let Matrix {
        mut fp,
        points,
        recipe,
        ..
    } = matrix;
    for (i, case) in cases.iter().enumerate() {
        if let Some(p) = case.proposal() {
            lock_proposal(&mut fp.settings, i, p);
        }
    }
    let limits = bind_specs(&recipe.specs, &mut fp.metric_names)?;
    let mut prefixes = Vec::new();
    let (runs, metadata) = if let Some(target) = fp.settings.get("min_yield") {
        let rule_flags = Flags::from([
            ("--auto-stop".into(), String::new()),
            ("--min-yield".into(), target.clone()),
            (
                "--alpha".into(),
                fp.settings.get("alpha").ok_or("missing alpha")?.clone(),
            ),
        ]);
        let rule = stop::parse(&rule_flags, false, &recipe.specs, recipe.runs)?
            .ok_or("invalid stopping rule")?;
        rule.run(&mut reader, points.len(), &limits, |reader, n, _| {
            prefixes.push(n);
            Ok(reader)
        })?
    } else {
        prefixes.push(recipe.runs);
        (recipe.runs, String::new())
    };
    let result = recipe.render(&reader, &cases, &fp, &limits, runs, &metadata)?;
    let mut output = None;
    if let Some(dir) = dir {
        if let Some(parent) = dir.parent() {
            fs::create_dir_all(parent).map_err(outcome::output)?;
        }
        let mut ledger =
            Campaign::open(dir, &fp, &points, false).map_err(|e| campaign_error(e, false))?;
        // Serial solve visits all points at each look, skipping chunks already
        // written by earlier looks. A fixed budget has just one prefix.
        let mut first = 0;
        for n in prefixes {
            let end = n.div_ceil(CHUNK_TRIALS as u64) as u32;
            for (i, id, trials) in reader.ordered_chunks() {
                if (first..end).contains(&id) {
                    ledger.append(i, id, trials).map_err(outcome::output)?;
                }
            }
            first = end;
        }
        output = Some(ledger);
    }
    publish(output, result)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shard_syntax_requires_two_bounded_decimal_integers() {
        for bad in [
            "0/3",
            "4/3",
            "1/0",
            "abc",
            "",
            "/",
            "1/",
            "/2",
            "-1/2",
            "+1/2",
            "1/+2",
            "1/ 2",
            "1/2/3",
            "1.0/2",
            "2/18446744073709551616",
        ] {
            let error = Shard::parse(bad).unwrap_err();
            assert!(error.to_string().contains("1 <= K <= M"), "{bad}");
            assert_eq!(outcome::classify(error.as_ref()), Exit::Usage);
        }
    }

    #[test]
    fn shard_selection_and_manifest_partition_the_same_global_indices() {
        for n in 0..=17 {
            for m in 1..=20 {
                let mut all = Vec::new();
                for k in 1..=m {
                    let s = Shard::parse(&format!("{k}/{m}")).unwrap();
                    assert!(s.indices(n).eq((0..n).filter(|&i| s.contains(i))));
                    all.extend(s.indices(n));
                }
                all.sort_unstable();
                assert!(all.into_iter().eq(0..n));
            }
        }
        let max = usize::MAX;
        assert!(Shard::parse(&format!("{max}/{max}"))
            .unwrap()
            .indices(8)
            .next()
            .is_none());
    }
}
