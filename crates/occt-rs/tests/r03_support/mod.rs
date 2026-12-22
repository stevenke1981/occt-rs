//! A hand-written 10 mm cube whose edges and faces can be expressed with any
//! entity, for entities Open CASCADE does not write.

use std::fmt::Write as _;

pub type P = [f64; 3];

/// Writes STEP instances with consecutive ids.
pub struct Data {
    pub text: String,
    next: u64,
}

impl Data {
    pub fn add(&mut self, body: &str) -> u64 {
        self.next += 1;
        let _ = writeln!(self.text, "#{} = {body};", self.next);
        self.next
    }

    pub fn point(&mut self, p: P) -> u64 {
        self.add(&format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p[0], p[1], p[2]
        ))
    }

    pub fn direction(&mut self, d: P) -> u64 {
        self.add(&format!("DIRECTION('',({:?},{:?},{:?}))", d[0], d[1], d[2]))
    }

    pub fn axis(&mut self, origin: P, z: P, x: P) -> u64 {
        let (o, z, x) = (self.point(origin), self.direction(z), self.direction(x));
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    /// `LINE` through `a` whose parameter runs from 0 at `a` to 1 at `b`.
    pub fn line(&mut self, a: P, b: P) -> u64 {
        let d = sub(b, a);
        let length = dot(d, d).sqrt();
        let p = self.point(a);
        let dir = self.direction(scale(d, 1.0 / length));
        let vector = self.add(&format!("VECTOR('',#{dir},{length:?})"));
        self.add(&format!("LINE('',#{p},#{vector})"))
    }
}

pub fn sub(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn along(a: P, b: P, s: f64) -> P {
    [a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s]
}

pub fn scale(a: P, s: f64) -> P {
    [a[0] * s, a[1] * s, a[2] * s]
}

pub fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// A face's corner and in-plane sides; `e1 x e2` points out of the cube.
#[derive(Clone, Copy)]
pub struct Side {
    pub origin: P,
    pub e1: P,
    pub e2: P,
}

impl Side {
    pub fn normal(&self) -> P {
        scale(cross(self.e1, self.e2), 0.01)
    }
}

const SIDES: [Side; 6] = [
    side([0., 0., 0.], [0., 10., 0.], [10., 0., 0.]),
    side([0., 0., 10.], [10., 0., 0.], [0., 10., 0.]),
    side([0., 0., 0.], [10., 0., 0.], [0., 0., 10.]),
    side([0., 10., 0.], [0., 0., 10.], [10., 0., 0.]),
    side([0., 0., 0.], [0., 0., 10.], [0., 10., 0.]),
    side([10., 0., 0.], [0., 10., 0.], [0., 0., 10.]),
];

const fn side(origin: P, e1: P, e2: P) -> Side {
    Side { origin, e1, e2 }
}

pub fn plane(data: &mut Data, side: Side) -> u64 {
    let axis = data.axis(side.origin, side.normal(), scale(side.e1, 0.1));
    data.add(&format!("PLANE('',#{axis})"))
}

pub fn line_edge(data: &mut Data, a: P, b: P) -> u64 {
    data.line(a, b)
}

pub struct Cube {
    pub edge: fn(&mut Data, P, P) -> u64,
    pub surface: fn(&mut Data, Side) -> u64,
    /// `ADVANCED_FACE`, `FACE_SURFACE` or `ORIENTED_FACE`.
    pub face: &'static str,
    pub faces: usize,
}

impl Default for Cube {
    fn default() -> Self {
        Self {
            edge: line_edge,
            surface: plane,
            face: "ADVANCED_FACE",
            faces: 6,
        }
    }
}

impl Cube {
    /// Writes the cube's shell and returns its id.
    pub fn shell(&self, data: &mut Data) -> u64 {
        let mut vertices: Vec<(P, u64)> = Vec::new();
        let mut edges: Vec<(u64, u64, u64)> = Vec::new();
        let mut faces = Vec::new();
        for (index, side) in SIDES.into_iter().take(self.faces).enumerate() {
            let c0 = side.origin;
            let c1 = along(c0, side.e1, 1.0);
            let c2 = along(c1, side.e2, 1.0);
            let c3 = along(c0, side.e2, 1.0);
            let ids: Vec<u64> = [c0, c1, c2, c3]
                .into_iter()
                .map(|p| {
                    if let Some(&(_, id)) = vertices.iter().find(|(q, _)| *q == p) {
                        return id;
                    }
                    let point = data.point(p);
                    let id = data.add(&format!("VERTEX_POINT('',#{point})"));
                    vertices.push((p, id));
                    id
                })
                .collect();
            let corners = [c0, c1, c2, c3];
            let mut uses = Vec::new();
            for k in 0..4 {
                let (from, to) = (ids[k], ids[(k + 1) % 4]);
                let found = edges
                    .iter()
                    .find(|e| (e.1, e.2) == (from, to) || (e.1, e.2) == (to, from));
                let (edge, forward) = match found {
                    Some(&(edge, start, _)) => (edge, start == from),
                    None => {
                        let curve = (self.edge)(data, corners[k], corners[(k + 1) % 4]);
                        let edge = data.add(&format!("EDGE_CURVE('',#{from},#{to},#{curve},.T.)"));
                        edges.push((edge, from, to));
                        (edge, true)
                    }
                };
                uses.push((edge, forward));
            }
            // Alternate ORIENTED_FACE flags, inverting the wrapped face for `.F.`.
            let inverted = self.face == "ORIENTED_FACE" && index % 2 == 1;
            if inverted {
                uses.reverse();
                for edge in &mut uses {
                    edge.1 = !edge.1;
                }
            }
            let oriented: Vec<String> = uses
                .into_iter()
                .map(|(edge, forward)| {
                    let flag = if forward { ".T." } else { ".F." };
                    format!(
                        "#{}",
                        data.add(&format!("ORIENTED_EDGE('',*,*,#{edge},{flag})"))
                    )
                })
                .collect();
            let wire = data.add(&format!("EDGE_LOOP('',({}))", oriented.join(",")));
            let bound = data.add(&format!("FACE_BOUND('',#{wire},.T.)"));
            let surface = (self.surface)(data, side);
            let kind = if self.face == "ORIENTED_FACE" {
                "ADVANCED_FACE"
            } else {
                self.face
            };
            let sense = if inverted { ".F." } else { ".T." };
            let mut face = data.add(&format!("{kind}('',(#{bound}),#{surface},{sense})"));
            if self.face == "ORIENTED_FACE" {
                let flag = if inverted { ".F." } else { ".T." };
                face = data.add(&format!("ORIENTED_FACE('',*,#{face},{flag})"));
            }
            faces.push(format!("#{face}"));
        }
        let kind = if self.faces == 6 {
            "CLOSED_SHELL"
        } else {
            "OPEN_SHELL"
        };
        data.add(&format!("{kind}('',({}))", faces.join(",")))
    }

    pub fn file(&self) -> String {
        file(|data| {
            let shell = self.shell(data);
            data.add(&format!("MANIFOLD_SOLID_BREP('',#{shell})"));
        })
    }
}

/// A complete exchange file around the instances written by `body`.
pub fn file(body: impl FnOnce(&mut Data)) -> String {
    let mut data = Data {
        text: String::new(),
        next: 0,
    };
    body(&mut data);
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
        data.text
    )
}
