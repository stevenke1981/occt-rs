//! STEP wireframe (`GEOMETRIC_CURVE_SET`) output of section curves.

use std::fmt::Write as _;

use occt_core::KernelResult;
use occt_io::StepProtocol;
use occt_math::{Dir3, Point3};

use super::load::unsupported;
use super::section::{Section, SectionGeometry};

struct Emitter {
    next: u64,
    data: String,
}

impl Emitter {
    fn add(&mut self, entity: &str) -> u64 {
        let id = self.next;
        self.next += 1;
        let _ = writeln!(self.data, "#{id} = {entity};");
        id
    }

    fn point(&mut self, p: Point3) -> u64 {
        self.add(&format!(
            "CARTESIAN_POINT('',({:.16E},{:.16E},{:.16E}))",
            p.x, p.y, p.z
        ))
    }

    fn direction(&mut self, d: Dir3) -> u64 {
        self.add(&format!(
            "DIRECTION('',({:.16E},{:.16E},{:.16E}))",
            d.as_vec().x,
            d.as_vec().y,
            d.as_vec().z
        ))
    }

    fn curve(&mut self, geometry: &SectionGeometry) -> KernelResult<u64> {
        Ok(match geometry {
            SectionGeometry::Line { start, end } => {
                let length = start.distance(*end);
                let dir = Dir3::try_from_vec(*end - *start)
                    .ok_or_else(|| unsupported("a degenerate section line"))?;
                let (p, q) = (self.point(*start), self.point(*end));
                let d = self.direction(dir);
                let v = self.add(&format!("VECTOR('',#{d},1.)"));
                let line = self.add(&format!("LINE('',#{p},#{v})"));
                self.add(&format!(
                    "TRIMMED_CURVE('',#{line},(#{p},PARAMETER_VALUE(0.)),\
                     (#{q},PARAMETER_VALUE({length:.16E})),.T.,.PARAMETER.)"
                ))
            }
            SectionGeometry::Circle {
                center,
                axis,
                x,
                radius,
                sweep,
            } => {
                let c = self.point(*center);
                let z = self.direction(*axis);
                let xd = self.direction(*x);
                let placement = self.add(&format!("AXIS2_PLACEMENT_3D('',#{c},#{z},#{xd})"));
                let circle = self.add(&format!("CIRCLE('',#{placement},{radius:.16E})"));
                if *sweep >= std::f64::consts::TAU - 1e-12 {
                    circle
                } else {
                    self.add(&format!(
                        "TRIMMED_CURVE('',#{circle},(PARAMETER_VALUE(0.)),\
                         (PARAMETER_VALUE({sweep:.16E})),.T.,.PARAMETER.)"
                    ))
                }
            }
            SectionGeometry::Spline { poles, knots } => {
                let ids: Vec<String> = poles
                    .iter()
                    .map(|&p| format!("#{}", self.point(p)))
                    .collect();
                let mut values: Vec<(f64, usize)> = Vec::new();
                for &k in knots {
                    match values.last_mut() {
                        Some(last) if last.0 == k => last.1 += 1,
                        _ => values.push((k, 1)),
                    }
                }
                let mults: Vec<String> = values.iter().map(|v| v.1.to_string()).collect();
                let distinct: Vec<String> =
                    values.iter().map(|v| format!("{:.16E}", v.0)).collect();
                self.add(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),\
                     .UNSPECIFIED.)",
                    ids.join(","),
                    mults.join(","),
                    distinct.join(",")
                ))
            }
        })
    }
}

/// A STEP file holding the section edges, in millimetres and radians.
pub fn write_step_curves(section: &Section, protocol: StepProtocol) -> KernelResult<String> {
    if section.curves.is_empty() {
        return Err(unsupported("the section is empty"));
    }
    let mut e = Emitter {
        next: 1,
        data: String::new(),
    };
    let mut curves = Vec::new();
    for curve in &section.curves {
        curves.push(format!("#{}", e.curve(&curve.geometry)?));
    }
    let set = e.add(&format!("GEOMETRIC_CURVE_SET('',({}))", curves.join(",")));
    let (schema, year, application) = match protocol {
        StepProtocol::Ap203 => (
            "CONFIG_CONTROL_DESIGN",
            1994,
            "configuration_control_3d_design",
        ),
        StepProtocol::Ap214 => (
            "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
            2000,
            "automotive_design",
        ),
        StepProtocol::Ap242 => (
            "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }",
            2014,
            "managed_model_based_3d_engineering",
        ),
    };
    let app = e.add(&format!("APPLICATION_CONTEXT('{application}')"));
    e.add(&format!(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','{application}',{year},#{app})"
    ));
    let product_context = e.add(&format!("PRODUCT_CONTEXT('',#{app},'mechanical')"));
    let product = e.add(&format!(
        "PRODUCT('section','section','',(#{product_context}))"
    ));
    let formation = e.add(&format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"));
    let definition_context = e.add(&format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
    ));
    let definition = e.add(&format!(
        "PRODUCT_DEFINITION('design','',#{formation},#{definition_context})"
    ));
    let shape = e.add(&format!("PRODUCT_DEFINITION_SHAPE('','',#{definition})"));
    let length = e.add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))");
    let angle = e.add("(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))");
    let solid_angle = e.add("(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())");
    let uncertainty = e.add(&format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-07),#{length},\
         'distance_accuracy_value','confusion accuracy')"
    ));
    let context = e.add(&format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
         GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{uncertainty})) \
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#{length},#{angle},#{solid_angle})) \
         REPRESENTATION_CONTEXT('',''))"
    ));
    let representation = e.add(&format!(
        "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION('',(#{set}),#{context})"
    ));
    e.add(&format!(
        "SHAPE_DEFINITION_REPRESENTATION(#{shape},#{representation})"
    ));
    Ok(format!(
        "ISO-10303-21;\nHEADER;\n\
         FILE_DESCRIPTION(('occt-rs section curves'),'2;1');\n\
         FILE_NAME('section','',(''),(''),'occt-rs','occt-rs','');\n\
         FILE_SCHEMA(('{schema}'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
        e.data
    ))
}
