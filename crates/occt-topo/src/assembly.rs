//! Hierarchical CAD assembly document with named parts, RGB colors, and local transforms
//! mirroring OCCT `XCAFDoc_ShapeTool` / `XCAFDoc_ColorTool`.

use occt_core::KernelResult;
use occt_math::Trsf;

use crate::store::BRepStore;
use crate::transform::transform_solid;
use crate::types::{Compound, CompoundId, SolidId};

/// Linear RGB color metadata (`Quantity_Color`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ColorRgb {
    pub r: f32,
    pub g: f32,
    pub b: f32,
}

impl ColorRgb {
    pub const STEEL: Self = Self {
        r: 0.72,
        g: 0.76,
        b: 0.82,
    };
    pub const BRASS: Self = Self {
        r: 0.85,
        g: 0.68,
        b: 0.25,
    };
    pub const ANODIZED_BLUE: Self = Self {
        r: 0.18,
        g: 0.45,
        b: 0.82,
    };

    #[must_use]
    pub const fn new(r: f32, g: f32, b: f32) -> Self {
        Self { r, g, b }
    }
}

/// Flattened world-space instance resolved from an [`Assembly`].
#[derive(Debug, Clone, PartialEq)]
pub struct AssemblyInstance {
    pub name: String,
    pub solid: SolidId,
    pub color: Option<ColorRgb>,
    pub world_transform: Trsf,
}

/// Hierarchical assembly node containing either a solid leaf or child sub-assemblies.
#[derive(Debug, Clone, PartialEq)]
pub struct AssemblyNode {
    pub name: String,
    pub local_transform: Trsf,
    pub color: Option<ColorRgb>,
    pub solid: Option<SolidId>,
    pub children: Vec<AssemblyNode>,
}

impl AssemblyNode {
    #[must_use]
    pub fn part(name: impl Into<String>, solid: SolidId, local_transform: Trsf) -> Self {
        Self {
            name: name.into(),
            local_transform,
            color: None,
            solid: Some(solid),
            children: Vec::new(),
        }
    }

    #[must_use]
    pub fn group(name: impl Into<String>, local_transform: Trsf, children: Vec<Self>) -> Self {
        Self {
            name: name.into(),
            local_transform,
            color: None,
            solid: None,
            children,
        }
    }

    #[must_use]
    pub fn with_color(mut self, color: ColorRgb) -> Self {
        self.color = Some(color);
        self
    }
}

/// Root CAD assembly tree (`TDocStd_Document` / `XCAFDoc_ShapeTool`).
#[derive(Debug, Clone, PartialEq)]
pub struct Assembly {
    pub name: String,
    pub roots: Vec<AssemblyNode>,
}

impl Assembly {
    #[must_use]
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            roots: Vec::new(),
        }
    }

    pub fn add_node(&mut self, node: AssemblyNode) {
        self.roots.push(node);
    }

    /// Recursively flattens the tree into world-space part instances (inheriting parent color if unset).
    #[must_use]
    pub fn flatten(&self) -> Vec<AssemblyInstance> {
        let mut out = Vec::new();
        for node in &self.roots {
            flatten_node(node, &Trsf::IDENTITY, None, &mut out);
        }
        out
    }

    /// Instantiates every part into `store` with its composed world transform and bundles them
    /// into a single `CompoundId`.
    pub fn build_compound(
        &self,
        store: &mut BRepStore,
    ) -> KernelResult<(CompoundId, Vec<AssemblyInstance>)> {
        let flat = self.flatten();
        let mut placed = Vec::with_capacity(flat.len());
        let mut solids = Vec::with_capacity(flat.len());
        for inst in flat {
            let sid = transform_solid(store, inst.solid, &inst.world_transform)?;
            solids.push(sid);
            placed.push(AssemblyInstance {
                name: inst.name,
                solid: sid,
                color: inst.color,
                world_transform: Trsf::IDENTITY,
            });
        }
        let cid = store.add_compound(Compound {
            solids,
            shells: Vec::new(),
            faces: Vec::new(),
        });
        Ok((cid, placed))
    }
}

fn flatten_node(
    node: &AssemblyNode,
    parent_trsf: &Trsf,
    inherited_color: Option<ColorRgb>,
    out: &mut Vec<AssemblyInstance>,
) {
    let world = parent_trsf.compose(&node.local_transform);
    let color = node.color.or(inherited_color);
    if let Some(solid) = node.solid {
        out.push(AssemblyInstance {
            name: node.name.clone(),
            solid,
            color,
            world_transform: world,
        });
    }
    for child in &node.children {
        flatten_node(child, &world, color, out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Shell, Solid};
    use occt_math::{Point3, Tolerance, Vec3};

    #[test]
    fn assembly_flattens_nested_transforms_and_colors() {
        let mut store = BRepStore::new();
        let empty_sh = store.add_shell(Shell::new(Vec::new(), false));
        let s1 = store.add_solid(Solid::new(empty_sh, Vec::new()));

        let mut asm = Assembly::new("gearbox");
        let sub = AssemblyNode::group(
            "housing_grp",
            Trsf::translation(Vec3::new(10.0, 0.0, 0.0)),
            vec![AssemblyNode::part(
                "bolt",
                s1,
                Trsf::translation(Vec3::new(0.0, 5.0, 0.0)),
            )],
        )
        .with_color(ColorRgb::BRASS);
        asm.add_node(sub);

        let flat = asm.flatten();
        assert_eq!(flat.len(), 1);
        assert_eq!(flat[0].name, "bolt");
        assert_eq!(flat[0].color, Some(ColorRgb::BRASS));
        let p = flat[0].world_transform.apply_point(Point3::ORIGIN);
        assert!(p.is_equal(Point3::new(10.0, 5.0, 0.0), Tolerance::STANDARD));
    }
}
