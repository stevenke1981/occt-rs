//! Small hand-written STEP files.
#![allow(dead_code)]

/// Numbered instances of one data section.
#[derive(Default)]
pub struct Data {
    text: String,
    next: u64,
}

impl Data {
    pub fn add(&mut self, entity: &str) -> u64 {
        self.next += 1;
        self.text.push_str(&format!("#{} = {entity};\n", self.next));
        self.next
    }

    pub fn point(&mut self, p: [f64; 3]) -> u64 {
        self.add(&format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            p[0], p[1], p[2]
        ))
    }

    pub fn direction(&mut self, d: [f64; 3]) -> u64 {
        self.add(&format!("DIRECTION('',({:?},{:?},{:?}))", d[0], d[1], d[2]))
    }

    pub fn axis1(&mut self, origin: [f64; 3], axis: [f64; 3]) -> u64 {
        let p = self.point(origin);
        let d = self.direction(axis);
        self.add(&format!("AXIS1_PLACEMENT('',#{p},#{d})"))
    }

    pub fn axis2(&mut self, origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> u64 {
        let p = self.point(origin);
        let z = self.direction(z);
        let x = self.direction(x);
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{p},#{z},#{x})"))
    }

    pub fn polyline(&mut self, points: &[[f64; 3]]) -> u64 {
        let mut refs: Vec<String> = points
            .iter()
            .map(|&p| format!("#{}", self.point(p)))
            .collect();
        refs.push(refs[0].clone());
        self.add(&format!("POLYLINE('',({}))", refs.join(",")))
    }

    /// A millimetre context with degrees for plane angles.
    pub fn context(&mut self) -> u64 {
        let length = self.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
        let radian = self.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
        let measure = self.add(&format!(
            "PLANE_ANGLE_MEASURE_WITH_UNIT(PLANE_ANGLE_MEASURE(0.0174532925199433),#{radian})"
        ));
        let dimensions = self.add("DIMENSIONAL_EXPONENTS(0.,0.,0.,0.,0.,0.,0.)");
        let degree = self.add(&format!(
            "(CONVERSION_BASED_UNIT('DEGREE',#{measure}) NAMED_UNIT(#{dimensions}) PLANE_ANGLE_UNIT())"
        ));
        self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{degree})) REPRESENTATION_CONTEXT('',''))"
        ))
    }

    pub fn file(self) -> String {
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('synthetic'),'2;1');\nFILE_NAME('synthetic','',(''),(''),'hand','hand','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.text
        )
    }
}
