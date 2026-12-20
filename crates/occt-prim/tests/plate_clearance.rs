use occt_math::{Point3, Tolerance};
use occt_prim::{AxialHole, MakePlateWithHoles};
use occt_topo::{BRepStore, validate_solid};

fn brute(p: &MakePlateWithHoles) -> bool {
    let t = Tolerance::STANDARD.confusion;
    p.holes.iter().enumerate().all(|(i, a)| {
        p.holes[i + 1..]
            .iter()
            .all(|b| (a.cx - b.cx).hypot(a.cy - b.cy) > a.radius + b.radius + t)
    })
}
fn plate(count: usize) -> MakePlateWithHoles {
    let holes = (0..count)
        .map(|i| AxialHole {
            cx: 5. + 10. * (i % 64) as f64,
            cy: 5. + 10. * (i / 64) as f64,
            radius: 1. + (i % 3) as f64,
        })
        .collect();
    MakePlateWithHoles::new(Point3::ORIGIN, 640., 640., 6., holes)
}
#[test]
fn sweep_matches_all_pairs() {
    for n in [2, 31, 32, 33, 90, 200] {
        for axis in 0..2 {
            for gap in [-1e-6, 0., 0.5e-7, 1e-7, 2e-7, 1e-5, 1.] {
                let mut p = plate(n);
                p.holes[1].cx = p.holes[0].cx + 3. + gap;
                if axis != 0 {
                    p.dy = 641.;
                    for h in &mut p.holes {
                        std::mem::swap(&mut h.cx, &mut h.cy);
                    }
                }
                p.holes.rotate_left(n / 2);
                assert_eq!(p.validate().is_ok(), brute(&p));
            }
        }
    }
    let mut p = plate(100);
    p.holes[99].cx = f64::NAN;
    assert!(p.validate().is_err());
    let mut store = BRepStore::new();
    let solid = plate(36).build(&mut store).expect("plate");
    assert!(
        validate_solid(&store, solid)
            .expect("check")
            .is_closed_manifold
    );
}

#[test]
#[ignore = "run in release with --ignored --nocapture"]
fn benchmark_clearance() {
    use std::{hint::black_box, time::Instant};
    let p = plate(2048);
    let mut samples = [vec![], vec![]];
    for i in 0..12 {
        for j in [i % 2, 1 - i % 2] {
            let start = Instant::now();
            let ok = if j == 0 {
                brute(black_box(&p))
            } else {
                black_box(&p).validate().is_ok()
            };
            assert!(ok);
            if i > 0 {
                samples[j].push(start.elapsed().as_micros());
            }
        }
    }
    for set in &mut samples {
        set.sort_unstable();
    }
    println!(
        "2048 holes, 11 alternating samples, median us: all pairs {}, sweep {}",
        samples[0][5], samples[1][5]
    );
}
