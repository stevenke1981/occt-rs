//! `TopLoc_Location`: rigid placements stored as chains of elementary datums.

use occt_math::{Ax3, Dir3, Point3, Vec3};

use occt_core::KernelResult;

use super::lex::{Lexer, bad, unsupported};

/// Longest datum chain accepted; composite entries can otherwise grow exponentially.
const MAX_CHAIN: usize = 64;
const MAX_POWER: i32 = 1024;

/// Reduced product `D0^p0 * D1^p1 * ...` (the last factor is applied first).
pub(super) type Chain = Vec<(u32, i32)>;

/// Rigid motion `x -> m * x + t`.
#[derive(Clone, Copy, Debug)]
pub(super) struct Motion {
    m: [[f64; 3]; 3],
    t: [f64; 3],
}

impl Motion {
    pub const IDENTITY: Self = Self {
        m: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
        t: [0.; 3],
    };

    fn then_after(self, inner: Self) -> Self {
        let mut out = Self::IDENTITY;
        for i in 0..3 {
            for j in 0..3 {
                out.m[i][j] = (0..3).map(|k| self.m[i][k] * inner.m[k][j]).sum();
            }
            out.t[i] = self.t[i] + (0..3).map(|k| self.m[i][k] * inner.t[k]).sum::<f64>();
        }
        out
    }

    fn inverse(self) -> Self {
        let mut out = Self::IDENTITY;
        for i in 0..3 {
            for j in 0..3 {
                out.m[i][j] = self.m[j][i];
            }
            out.t[i] = -(0..3).map(|k| self.m[k][i] * self.t[k]).sum::<f64>();
        }
        out
    }

    pub fn vec(&self, v: Vec3) -> Vec3 {
        let a = v.to_array();
        let r = |i: usize| (0..3).map(|k| self.m[i][k] * a[k]).sum::<f64>();
        Vec3::new(r(0), r(1), r(2))
    }

    pub fn point(&self, p: Point3) -> Point3 {
        let v = self.vec(Vec3::new(p.x, p.y, p.z));
        Point3::new(v.x + self.t[0], v.y + self.t[1], v.z + self.t[2])
    }

    pub fn dir(&self, d: Dir3) -> Dir3 {
        Dir3::try_from_vec(self.vec(d.as_vec())).unwrap_or(d)
    }

    pub fn frame(&self, f: Ax3) -> Ax3 {
        Ax3 {
            origin: self.point(f.origin),
            x_dir: self.dir(f.x_dir),
            y_dir: self.dir(f.y_dir),
            z_dir: self.dir(f.z_dir),
        }
    }

    fn check_rigid(&self) -> KernelResult<()> {
        for i in 0..3 {
            for j in 0..3 {
                let dot: f64 = (0..3).map(|k| self.m[k][i] * self.m[k][j]).sum();
                if (dot - f64::from(u8::from(i == j))).abs() > 1e-9 {
                    return Err(unsupported("scaled or sheared location"));
                }
            }
        }
        let m = &self.m;
        let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
        if det < 0.0 {
            return Err(unsupported("mirroring location"));
        }
        Ok(())
    }
}

/// `left * right`, merging adjacent powers of one datum.
pub(super) fn concat(left: &[(u32, i32)], right: &[(u32, i32)]) -> KernelResult<Chain> {
    let mut out = left.to_vec();
    for &(datum, power) in right {
        match out.last_mut() {
            Some(last) if last.0 == datum => {
                last.1 = last.1.saturating_add(power);
                if last.1 == 0 {
                    out.pop();
                }
            }
            _ => out.push((datum, power)),
        }
        if out.len() > MAX_CHAIN || out.last().is_some_and(|l| l.1.abs() > MAX_POWER) {
            return Err(bad("location chain is too long"));
        }
    }
    Ok(out)
}

pub(super) fn inverse(chain: &[(u32, i32)]) -> Chain {
    chain.iter().rev().map(|&(d, p)| (d, -p)).collect()
}

pub(super) struct Locations {
    datums: Vec<Motion>,
    entries: Vec<Chain>,
}

impl Locations {
    pub fn read(lex: &mut Lexer<'_>) -> KernelResult<Self> {
        let n = lex.section("Locations", 3)?;
        let mut out = Self {
            datums: Vec::new(),
            entries: Vec::new(),
        };
        for _ in 0..n {
            match lex.int()? {
                1 => {
                    let v: [f64; 12] = lex.reals()?;
                    let mut motion = Motion::IDENTITY;
                    for i in 0..3 {
                        motion.m[i].copy_from_slice(&v[4 * i..4 * i + 3]);
                        motion.t[i] = v[4 * i + 3];
                    }
                    motion.check_rigid()?;
                    let datum =
                        u32::try_from(out.datums.len()).map_err(|_| bad("too many locations"))?;
                    out.datums.push(motion);
                    out.entries.push(vec![(datum, 1)]);
                }
                2 => {
                    let mut chain = Chain::new();
                    let mut factors = 0;
                    loop {
                        let index = lex.index()?;
                        if index == 0 {
                            break;
                        }
                        let base = out.entry(index)?.to_vec();
                        let power = i32::try_from(lex.int()?)
                            .ok()
                            .filter(|p| p.abs() <= MAX_POWER)
                            .ok_or_else(|| bad("location power out of range"))?;
                        factors += 1;
                        if factors > MAX_CHAIN {
                            return Err(bad("location chain is too long"));
                        }
                        chain = concat(&powered(&base, power)?, &chain)?;
                    }
                    out.entries.push(chain);
                }
                _ => return Err(bad("unknown location type")),
            }
        }
        Ok(out)
    }

    /// Entry `index` of the table (1-based); 0 is the identity.
    pub fn entry(&self, index: usize) -> KernelResult<&[(u32, i32)]> {
        if index == 0 {
            return Ok(&[]);
        }
        self.entries
            .get(index - 1)
            .map(Vec::as_slice)
            .ok_or_else(|| bad("location index out of range"))
    }

    pub fn motion(&self, chain: &[(u32, i32)]) -> Motion {
        let mut out = Motion::IDENTITY;
        for &(datum, power) in chain {
            let Some(&base) = self.datums.get(datum as usize) else {
                continue;
            };
            let step = if power < 0 { base.inverse() } else { base };
            for _ in 0..power.unsigned_abs() {
                out = out.then_after(step);
            }
        }
        out
    }
}

fn powered(base: &[(u32, i32)], power: i32) -> KernelResult<Chain> {
    if let &[(datum, p)] = base {
        let value = p.saturating_mul(power);
        return concat(&[], &[(datum, value)]).map(|c| if value == 0 { Vec::new() } else { c });
    }
    let step = if power < 0 {
        inverse(base)
    } else {
        base.to_vec()
    };
    let mut out = Chain::new();
    for _ in 0..power.unsigned_abs() {
        out = concat(&out, &step)?;
        if out.is_empty() {
            break;
        }
    }
    Ok(out)
}
