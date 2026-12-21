use occt_math::{BBox2, Point2};
fn layout(n: usize) -> Vec<BBox2> {
    (0..n)
        .map(|k| {
            let x = ((k * 29) % 73) as f64;
            let y = ((k * 47) % 127) as f64;
            BBox2 {
                min: Point2::new(x, y),
                max: Point2::new(x + 2., y + (k % 6) as f64),
            }
        })
        .collect()
}
fn baseline(v: &[BBox2], t: f64) -> Vec<(usize, usize)> {
    let mut hits = vec![];
    for (i, b) in v.iter().enumerate() {
        for (j, c) in v.iter().enumerate().skip(i + 1) {
            if b.overlaps(c, t) {
                hits.push((i, j));
            }
        }
    }
    hits
}
fn fast(v: &[BBox2], t: f64) -> Vec<(usize, usize)> {
    let mut hits = vec![];
    BBox2::for_each_overlap(v, t, |i, j| hits.push((i, j)));
    hits
}
#[test]
fn check_bounds() {
    for count in [0, 1, 31, 32, 33, 91, 127, 128, 129, 224] {
        let mut v = layout(count);
        for _ in 0..2 {
            for t in [-0.5, 0., 0.001, 1., f64::NAN] {
                let mut pairs = fast(&v, t);
                pairs.sort_unstable();
                assert_eq!(pairs, baseline(&v, t));
            }
            for b in &mut v {
                std::mem::swap(&mut b.min.x, &mut b.min.y);
                std::mem::swap(&mut b.max.x, &mut b.max.y);
            }
        }
    }
    let mut v = layout(80);
    v[4] = v[0];
    v[1].max.x = f64::NAN;
    assert_eq!(fast(&v, 1.), baseline(&v, 1.));
}
#[test]
#[ignore = "release timing"]
fn bench_bounds() {
    use std::{hint::black_box, time::Instant};
    let v = layout(4096);
    let mut samples = [vec![], vec![]];
    let expected = baseline(&v, 0.).len();
    for k in 0..12 {
        for j in [k % 2, 1 - k % 2] {
            let start = Instant::now();
            let p = if j == 0 {
                baseline(black_box(&v), 0.)
            } else {
                fast(black_box(&v), 0.)
            };
            assert_eq!(black_box(p).len(), expected);
            if k > 0 {
                samples[j].push(start.elapsed().as_micros());
            }
        }
    }
    for s in &mut samples {
        s.sort_unstable()
    }
    println!(
        "4096 rectangles, {expected} pairs, n=11 alternating median us brute={} sweep={}",
        samples[0][5], samples[1][5]
    );
}

#[test]
fn strips_on_either_axis() {
    for horizontal in [true, false] {
        let p = |x, y| {
            if horizontal {
                Point2::new(x, y)
            } else {
                Point2::new(y, x)
            }
        };
        let v: Vec<_> = (0..160)
            .rev()
            .map(|i| BBox2 {
                min: p(0., f64::from(i)),
                max: p(500., f64::from(i) + 1.),
            })
            .collect();
        for t in [-0.01, 0., 1.5] {
            let mut pairs = fast(&v, t);
            pairs.sort_unstable();
            assert_eq!(pairs, baseline(&v, t));
        }
    }
}

#[test]
fn dense_rows_and_partial_groups() {
    let mut v = layout(907);
    for b in &mut v {
        b.max.x += 3.;
        b.max.y += 4.;
    }
    for _ in 0..2 {
        for t in [-1., 0., 0.125, 3.] {
            let mut hits = fast(&v, t);
            hits.sort_unstable();
            assert_eq!(hits, baseline(&v, t));
        }
        for b in &mut v {
            std::mem::swap(&mut b.min.x, &mut b.min.y);
            std::mem::swap(&mut b.max.x, &mut b.max.y);
        }
    }
}

#[test]
fn repeated_rows_with_unsorted_ends() {
    let mut v = Vec::new();
    for row in 0..23 {
        for k in 0..47 {
            let x = row as f64;
            let y = ((k * 17) % 47) as f64;
            v.push(BBox2 {
                min: Point2::new(x, y),
                max: Point2::new(x + (k % 3) as f64, y + if k % 6 == 0 { 18. } else { 1. }),
            });
        }
    }
    for _ in 0..2 {
        for t in [-1.5, -0.1, 0., 0.12, 2.] {
            let mut hits = fast(&v, t);
            hits.sort_unstable();
            assert_eq!(hits, baseline(&v, t));
        }
        for b in &mut v {
            std::mem::swap(&mut b.min.x, &mut b.min.y);
            std::mem::swap(&mut b.max.x, &mut b.max.y);
        }
    }
}

#[test]
fn ordered_grid_transpose_and_reversed_rows() {
    let mut v: Vec<_> = (0..41 * 32)
        .map(|i| {
            let y = (i / 41) as f64;
            let x = if i / 41 % 2 == 0 { i % 41 } else { 40 - i % 41 } as f64;
            BBox2 {
                min: Point2::new(x, y),
                max: Point2::new(x + 1.1, y + 1.),
            }
        })
        .collect();
    for _ in 0..2 {
        for tol in [-0.1, 0., 0.2] {
            let mut hits = fast(&v, tol);
            hits.sort_unstable();
            assert_eq!(hits, baseline(&v, tol));
        }
        for b in &mut v {
            std::mem::swap(&mut b.min.x, &mut b.min.y);
            std::mem::swap(&mut b.max.x, &mut b.max.y);
        }
    }
}

#[test]
fn irregular_labels_and_short_reversed_end_rows() {
    let mut cells = Vec::new();
    for y in 0..40 {
        let n = match y % 11 {
            0 => 1,
            1 => 7,
            _ => 48,
        };
        for x in (0..n).rev() {
            let (u, v) = (f64::from(x), f64::from(y));
            cells.push(BBox2 {
                min: Point2::new(u, v),
                max: Point2::new(u + 1.2, v + if x % 9 == 0 { 2. } else { 1. }),
            });
        }
    }
    for _ in 0..2 {
        for tolerance in [-0.1, 0., 0.25] {
            let mut hits = fast(&cells, tolerance);
            hits.sort_unstable();
            assert_eq!(hits, baseline(&cells, tolerance));
        }
        for b in &mut cells {
            std::mem::swap(&mut b.min.x, &mut b.min.y);
            std::mem::swap(&mut b.max.x, &mut b.max.y);
        }
    }
}
