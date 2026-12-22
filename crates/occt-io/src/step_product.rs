//! Product structure, management data and presentation styles required by each
//! application protocol.

use occt_core::{KernelError, KernelResult};
use occt_topo::ColorRgb;

use crate::step::StepProtocol;
use crate::step_brep::StepEmitter;

/// The fixed time stamp of the file header, as `(year, month, day)`.
const DATE: (u32, u32, u32) = (2026, 12, 19);

/// Entities that AP203 management data refers to.
#[derive(Debug, Default)]
pub(crate) struct Managed {
    products: Vec<u64>,
    formations: Vec<u64>,
    definitions: Vec<u64>,
    /// `NEXT_ASSEMBLY_USAGE_OCCURRENCE` instances.
    usages: Vec<u64>,
    parts: Vec<u64>,
    assemblies: Vec<u64>,
}

fn refs(ids: &[u64]) -> String {
    ids.iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",")
}

impl StepEmitter {
    /// Application context entities; returns the product and the product
    /// definition context.
    pub(crate) fn application(&mut self) -> (u64, u64) {
        let protocol = self.protocol;
        let app = self.emit(&format!(
            "APPLICATION_CONTEXT('{}')",
            protocol.application_context()
        ));
        self.emit(&format!(
            "APPLICATION_PROTOCOL_DEFINITION('international standard','{}',{},#{app})",
            protocol.application_protocol(),
            protocol.application_year()
        ));
        if protocol == StepProtocol::Ap203 {
            (
                self.emit(&format!("MECHANICAL_CONTEXT('',#{app},'mechanical')")),
                self.emit(&format!("DESIGN_CONTEXT('',#{app},'design')")),
            )
        } else {
            (
                self.emit(&format!("PRODUCT_CONTEXT('',#{app},'mechanical')")),
                self.emit(&format!(
                    "PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design')"
                )),
            )
        }
    }

    /// `PRODUCT` to `PRODUCT_DEFINITION`; returns the definition. `name` must be
    /// escaped already.
    pub(crate) fn product_definition(
        &mut self,
        name: &str,
        part: bool,
        product_ctx: u64,
        def_ctx: u64,
    ) -> u64 {
        let number = self.next_id();
        let product = self.emit(&format!(
            "PRODUCT('product_{number}','{name}','',(#{product_ctx}))"
        ));
        let formation = if self.protocol == StepProtocol::Ap203 {
            self.emit(&format!(
                "PRODUCT_DEFINITION_FORMATION_WITH_SPECIFIED_SOURCE('','',#{product},.NOT_KNOWN.)"
            ))
        } else {
            self.emit(&format!("PRODUCT_DEFINITION_FORMATION('','',#{product})"))
        };
        let definition = self.emit(&format!(
            "PRODUCT_DEFINITION('design','',#{formation},#{def_ctx})"
        ));
        let managed = &mut self.managed;
        managed.products.push(product);
        managed.formations.push(formation);
        managed.definitions.push(definition);
        if part {
            managed.parts.push(product);
        } else {
            managed.assemblies.push(product);
        }
        definition
    }

    /// Records an assembly usage for the management data.
    pub(crate) fn assembly_usage(&mut self, usage: u64) {
        self.managed.usages.push(usage);
    }

    /// Product categories and, for AP203, the approval, person, date and
    /// security data its global rules require. Call once, after all products.
    pub(crate) fn product_management(&mut self) {
        let managed = std::mem::take(&mut self.managed);
        if managed.products.is_empty() {
            return;
        }
        if self.protocol != StepProtocol::Ap203 {
            self.emit(&format!(
                "PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,({}))",
                refs(&managed.products)
            ));
            return;
        }
        let part = self.emit("PRODUCT_CATEGORY('part',$)");
        for (name, products) in [
            ("detail", &managed.parts),
            ("assembly", &managed.assemblies),
        ] {
            if products.is_empty() {
                continue;
            }
            let category = self.emit(&format!(
                "PRODUCT_RELATED_PRODUCT_CATEGORY('{name}',$,({}))",
                refs(products)
            ));
            self.emit(&format!(
                "PRODUCT_CATEGORY_RELATIONSHIP('','',#{part},#{category})"
            ));
        }
        let person = self.emit("PERSON('occt-rs','occt-rs',$,$,$,$)");
        let organization = self.emit("ORGANIZATION('occt-rs','occt-rs','')");
        let who = self.emit(&format!(
            "PERSON_AND_ORGANIZATION(#{person},#{organization})"
        ));
        let (year, month, day) = DATE;
        let date = self.emit(&format!("CALENDAR_DATE({year},{day},{month})"));
        let zone = self.emit("COORDINATED_UNIVERSAL_TIME_OFFSET(0,$,.EXACT.)");
        let time = self.emit(&format!("LOCAL_TIME(0,0,$,#{zone})"));
        let when = self.emit(&format!("DATE_AND_TIME(#{date},#{time})"));
        let level = self.emit("SECURITY_CLASSIFICATION_LEVEL('unclassified')");
        let security = self.emit(&format!("SECURITY_CLASSIFICATION('','',#{level})"));
        let classified: Vec<u64> = managed
            .formations
            .iter()
            .chain(&managed.usages)
            .copied()
            .collect();
        self.emit(&format!(
            "CC_DESIGN_SECURITY_CLASSIFICATION(#{security},({}))",
            refs(&classified)
        ));
        let authored: Vec<u64> = managed
            .formations
            .iter()
            .chain(&managed.definitions)
            .copied()
            .collect();
        for (role, items) in [
            ("creator", refs(&authored)),
            ("design_owner", refs(&managed.products)),
            ("design_supplier", refs(&managed.formations)),
            ("classification_officer", format!("#{security}")),
        ] {
            let role = self.emit(&format!("PERSON_AND_ORGANIZATION_ROLE('{role}')"));
            self.emit(&format!(
                "CC_DESIGN_PERSON_AND_ORGANIZATION_ASSIGNMENT(#{who},#{role},({items}))"
            ));
        }
        for (role, items) in [
            ("creation_date", refs(&managed.definitions)),
            ("classification_date", format!("#{security}")),
        ] {
            let role = self.emit(&format!("DATE_TIME_ROLE('{role}')"));
            self.emit(&format!(
                "CC_DESIGN_DATE_AND_TIME_ASSIGNMENT(#{when},#{role},({items}))"
            ));
        }
        let status = self.emit("APPROVAL_STATUS('not_yet_approved')");
        let approval = self.emit(&format!("APPROVAL(#{status},'')"));
        self.emit(&format!(
            "CC_DESIGN_APPROVAL(#{approval},({},#{security}))",
            refs(&authored)
        ));
        let approver = self.emit("APPROVAL_ROLE('approver')");
        self.emit(&format!(
            "APPROVAL_PERSON_ORGANIZATION(#{who},#{approval},#{approver})"
        ));
        self.emit(&format!("APPROVAL_DATE_TIME(#{when},#{approval})"));
    }

    /// A surface style of one colour, referenced by style assignments.
    pub(crate) fn surface_style(&mut self, c: ColorRgb) -> KernelResult<u64> {
        if ![c.r, c.g, c.b]
            .iter()
            .all(|v| v.is_finite() && (0.0..=1.0).contains(v))
        {
            return Err(KernelError::InvalidParameter {
                context: "write_step",
                detail: "RGB channels must be in [0,1]".into(),
            });
        }
        // ColorRgb stores linear light. STEPCAF exchanges COLOUR_RGB in sRGB.
        let [r, g, b] = [c.r, c.g, c.b].map(|value| {
            let v = f64::from(value);
            if v <= 0.0031308 {
                12.92 * v
            } else {
                1.055 * v.powf(1. / 2.4) - 0.055
            }
        });
        let rgb = self.emit(&format!("COLOUR_RGB('',{r:.16E},{g:.16E},{b:.16E})"));
        let fill = self.emit(&format!("FILL_AREA_STYLE_COLOUR('',#{rgb})"));
        let style = self.emit(&format!("FILL_AREA_STYLE('',(#{fill}))"));
        let area = self.emit(&format!("SURFACE_STYLE_FILL_AREA(#{style})"));
        let side = self.emit(&format!("SURFACE_SIDE_STYLE('',(#{area}))"));
        Ok(self.emit(&format!("SURFACE_STYLE_USAGE(.BOTH.,#{side})")))
    }
}
