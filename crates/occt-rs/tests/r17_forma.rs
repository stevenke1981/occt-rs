//! `occt-forma` requests answered from files, as Forma 3D sends them.
//! `scripts/crosscheck_forma_worker.py` compares many more with Open CASCADE.

use std::f64::consts::PI;
use std::path::PathBuf;

use occt_rs::exchange;
use occt_rs::exchange::json::Json;
use occt_rs::forma::{self, json};
use occt_rs::io::{solid_properties, write_brep_solids, write_step_solid};
use occt_rs::math::{Ax3, Dir3, Point3};
use occt_rs::prim::{MakeBox, MakeCylinder};
use occt_rs::topo::{BRepStore, SolidId};

type Outcome = Result<(), Box<dyn std::error::Error>>;

/// A working directory removed afterwards.
struct Job(PathBuf);

impl Job {
    fn new(name: &str, request: &Json) -> std::io::Result<Self> {
        let dir = std::env::temp_dir().join(format!("occt-forma-{}-{name}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        std::fs::write(dir.join("job.json"), request.to_string())?;
        Ok(Self(dir))
    }

    fn result(&self) -> Result<json::Value, Box<dyn std::error::Error>> {
        Ok(json::parse(&std::fs::read(self.0.join("result.json"))?)?)
    }
}

impl Drop for Job {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A 10 x 8 x 4 block and an upright cylinder of radius 1.5 through it at
/// (4, 4).
fn block_and_pin() -> Result<(BRepStore, SolidId, SolidId), Box<dyn std::error::Error>> {
    let mut store = BRepStore::new();
    let block = MakeBox::new(Point3::ORIGIN, 10.0, 8.0, 4.0).build(&mut store)?;
    let frame = Ax3 {
        origin: Point3::new(4.0, 4.0, -1.0),
        x_dir: Dir3::X,
        y_dir: Dir3::Y,
        z_dir: Dir3::Z,
    };
    let pin = MakeCylinder::new(frame, 1.5, 6.0).build(&mut store)?;
    Ok((store, block, pin))
}

fn placed(id: &str, brep: String, x: f64) -> Json {
    let matrix = [1.0, 0.0, 0.0, x, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0];
    Json::Obj(vec![
        ("id", Json::str(id)),
        ("brep", Json::Str(brep)),
        ("matrix", Json::nums(&matrix)),
    ])
}

fn precision(kind: &'static str, more: Vec<(&'static str, Json)>) -> Json {
    let mut all = vec![
        ("op", Json::str("precision")),
        ("kind", Json::str(kind)),
        ("tolerance", Json::Num(0.02)),
    ];
    all.extend(more);
    Json::Obj(all)
}

/// Exact volume of the solids in a `brep` answer.
fn volume(answer: &json::Value) -> Result<f64, Box<dyn std::error::Error>> {
    let text = answer.field("brep")?.str()?;
    let mut set = exchange::load_bytes(text.as_bytes(), None)?;
    Ok(exchange::report(&mut set)?.volume)
}

#[test]
fn precision_cut_drills_the_block() -> Outcome {
    let (store, block, pin) = block_and_pin()?;
    let operands = vec![
        placed("a", write_brep_solids(&store, &[block])?, 0.0),
        placed("b", write_brep_solids(&store, &[pin])?, 1.0),
    ];
    let job = Job::new(
        "cut",
        &precision("cut", vec![("operands", Json::Arr(operands))]),
    )?;
    forma::run(&job.0)?;
    let found = volume(&job.result()?)?;
    assert!((found - (320.0 - 9.0 * PI)).abs() < 1e-6, "{found}");
    Ok(())
}

#[test]
fn precision_revolves_a_square() -> Outcome {
    let corners = [[2.5, -0.5], [3.5, -0.5], [3.5, 0.5], [2.5, 0.5]];
    let points = corners.map(|[x, y]| Json::nums(&[x, y, 0.0])).to_vec();
    let square = Json::Obj(vec![
        ("kind", Json::str("polyline")),
        ("points", Json::Arr(points)),
    ]);
    let request = precision(
        "revolve",
        vec![
            ("sections", Json::Arr(vec![square])),
            ("values", Json::nums(&[0.0, 90.0])),
        ],
    );
    let job = Job::new("revolve", &request)?;
    forma::run(&job.0)?;
    let found = volume(&job.result()?)?;
    assert!((found - 1.5 * PI).abs() < 1e-9, "{found}");
    Ok(())
}

#[test]
fn solid_gaps_tell_clearance_contact_and_overlap() -> Outcome {
    let (store, block, _) = block_and_pin()?;
    let brep = write_brep_solids(&store, &[block])?;
    let items = [("a", 0.0), ("b", 10.05), ("c", 20.05), ("d", 29.05)];
    let items = items.map(|(id, x)| placed(id, brep.clone(), x)).to_vec();
    let request = Json::Obj(vec![
        ("op", Json::str("solid-gaps")),
        ("gap", Json::Num(0.1)),
        ("items", Json::Arr(items)),
    ]);
    let job = Job::new("gaps", &request)?;
    forma::run(&job.0)?;
    let answer = job.result()?;
    let expected = [
        ("clearance", 0.05, 0.0),
        ("contact", 0.0, 0.0),
        ("overlap", 0.0, 32.0),
    ];
    let issues = answer.field("issues")?.arr()?;
    assert_eq!(issues.len(), expected.len());
    for (issue, (status, distance, volume)) in issues.iter().zip(expected) {
        assert_eq!(issue.field("status")?.str()?, status);
        assert!((issue.field("distance")?.num()? - distance).abs() < 1e-7);
        assert!((issue.field("volume")?.num()? - volume).abs() < 1e-7);
    }
    Ok(())
}

#[test]
fn intersection_writes_the_common_solid() -> Outcome {
    let (store, block, pin) = block_and_pin()?;
    let request = Json::Obj(vec![
        ("op", Json::str("intersection")),
        ("mode", Json::str("intersect")),
        ("a", Json::Str(write_step_solid(&store, block, "a")?)),
        ("b", Json::Str(write_step_solid(&store, pin, "b")?)),
    ]);
    let job = Job::new("common", &request)?;
    forma::run(&job.0)?;
    let text = std::fs::read(job.0.join("result.step"))?;
    let mut set = exchange::load_bytes(&text, None)?;
    let found = exchange::report(&mut set)?;
    assert_eq!(found.solids, 1);
    assert!((found.volume - 9.0 * PI).abs() < 1e-6);
    let whole = solid_properties(&store, pin)?.volume;
    assert!(found.volume < whole);
    Ok(())
}

#[test]
fn unsupported_requests_are_refused_without_a_result() -> Outcome {
    let request = Json::Obj(vec![("op", Json::str("shell"))]);
    let job = Job::new("shell", &request)?;
    let Err(refusal) = forma::run(&job.0) else {
        panic!("shell was answered");
    };
    assert!(refusal.message().starts_with("unsupported"));
    assert!(!job.0.join("result.json").exists());
    Ok(())
}
