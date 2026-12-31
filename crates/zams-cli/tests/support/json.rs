//! Access the numerical output of a zams.result/3 report. Never compare a
//! truncated stdout preview to a full numerical reference.
#![allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod reader;
pub use reader::{parse, Json};

impl Json {
    pub fn single_run(&self) -> &Self {
        assert_eq!(self["schema"].string(), "zams.result/3");
        assert!(matches!(self["truncated"], Self::False));
        let [run] = self["runs"].array() else {
            panic!("expected exactly one run: {self:?}");
        };
        run
    }

    pub fn table(&self) -> &Self {
        let table = &self.single_run()["table"];
        assert!(
            matches!(table["truncated"], Self::False),
            "use -o FILE.json for a complete table"
        );
        assert_eq!(
            table["rows"].array().len() as f64,
            table["total_rows"].number()
        );
        table
    }
}

/// Reassemble a sweep in CSV order, keeping the axes on every row.
/// A different layout or omitted point must fail the numerical oracle.
pub fn sweep_table(text: &str) -> Json {
    let report = parse(text);
    assert_eq!(report["schema"].string(), "zams.result/3");
    assert!(matches!(report["truncated"], Json::False));
    let Json::Object(mut doc) = report else {
        unreachable!()
    };
    let Some(Json::Array(points)) = doc.remove("runs") else {
        panic!("missing runs")
    };
    assert_eq!(doc["total_rows"].number(), points.len() as f64);
    let mut columns = None;
    let mut rows = Vec::new();
    for (index, point) in points.into_iter().enumerate() {
        assert_eq!(point["index"].number(), index as f64);
        let Json::Object(mut point) = point else {
            unreachable!()
        };
        let Some(Json::Object(mut table)) = point.remove("table") else {
            panic!("missing table")
        };
        assert!(matches!(table["truncated"], Json::False));
        let names: Vec<_> = table["columns"]
            .array()
            .iter()
            .map(|col| col["name"].string().to_owned())
            .collect();
        assert_eq!(columns.get_or_insert_with(|| names.clone()), &names);
        let Some(Json::Array(data)) = table.remove("rows") else {
            panic!("missing rows")
        };
        assert_eq!(data.len() as f64, table["total_rows"].number());
        assert!(data.iter().all(|row| row.array().len() == names.len()));
        rows.extend(data);
    }
    let columns = columns
        .expect("empty sweep")
        .into_iter()
        .map(Json::String)
        .collect();
    Json::Object(
        [
            ("columns".into(), Json::Array(columns)),
            ("rows".into(), Json::Array(rows)),
        ]
        .into(),
    )
}
