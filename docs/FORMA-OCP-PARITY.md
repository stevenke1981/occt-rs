# Forma 3D: OCP parity

What Forma 3D's Python OCP workers (`cad.py`, `cad_intersection.py`,
`cad_enclosure.py`) do with Open CASCADE, and what replaces it in occt-rs.

Status:

- **native**: exact equivalent, exercised by running it.
- **partial**: works for a subset, approximates, or behaves differently.
- **missing**: no equivalent.

Evidence:

- *oracle*: `scripts/oracle_forma_exchange.py`, compared with OCP 7.9 to 1e-5.
- *test*: `crates/occt-rs/tests/r10_exchange.rs`.
- *probe*: a one-off call made while writing this table.

`exchange::` is `occt_rs::exchange`; other paths are `occt_rs::` re-exports.

## Exchange and intersection (`cad.py`, `cad_intersection.py`)

| OCP operation | occt-rs equivalent | Status | Evidence and limits |
| --- | --- | --- | --- |
| `STEPControl_Reader`, `IGESControl_Reader`, `BRepTools.Read_s` | `exchange::load_path`, `load_bytes`, `ShapeSet::append_path` | partial | oracle: STEP (`scripts/oracle_step_exchange.py`), IGES, BREP, multi-solid, assembly; test `r12_*`: lone IGES faces, curve-only IGES, surface models, names, colours, layers, materials, validation properties, tessellations (`ShapeSet::meshes`, not exact), CSG and swept solids. Partial revolutions, oblique circle extrusions and self-intersecting tori in CSG files are refused. Curve-only STEP is read as wires (`r15_wires.rs`). CATIA, SolidWorks, NX, Creo and Inventor styles are tested on synthetic files only |
| Single-product / single-solid check | `exchange::report` (`solids`, `valid`) | native | oracle `info` |
| Rootless `occt-rs` STEP (`read_single_occt_solid`) | `exchange::load_bytes` | native | probe: product structure removed, one solid loaded |
| `TopExp_Explorer` counts | `exchange::report` | native | test, oracle face counts |
| `BRepCheck_Analyzer` | `analysis::check_shape`, `exchange::deep_report` (`exchange::report` stays topological) | partial | `r13_check.rs`: 12 invalid shapes reported (two of them OCCT calls valid: a reversed solid and a cavity crossing the outer shell), 12 valid OCCT shapes and 7 boolean results clean. Analytic, NURBS and spline-sweep faces; a test that cannot finish is listed as unchecked |
| `BRepGProp` volume and area | `exchange::report`, `Combined` | native | oracle |
| `BRepBndLib.AddOptimal` | `exchange::body_bbox`, `set_bbox` | native | oracle box within 1e-5 |
| `BRepMesh_IncrementalMesh`, per-face triangulation | `exchange::display_mesh` | partial | watertight per face (test). Chord tolerance only, no angular deflection |
| `STEPControl_Writer` | `exchange::write_shapes(.., Format::Step, ..)` | partial | oracle AP203/AP214/AP242, solids, cavities, open shells and loose faces, OCCT check lists as clean as for its own files. Product structure, names, body, face and occurrence colours, layers, materials and validation properties (`r15_*`, `scripts/oracle_step_attributes.py`); faceted and NURBS-only writers name a product too |
| `IGESControl_Writer('MM', 0)` | `exchange::write_shapes(.., Format::Iges, ..)` | native | oracle. Writes type 186 solids, not loose faces; type 144 when a face has no boundary loop (full sphere or torus) |
| `BRepTools.Write_s` | `exchange::write_shapes(.., Format::Brep, ..)` | native | oracle `to brep`, test; probe: trimmed patch with a hole |
| `BRepBuilderAPI_Sewing` and its single-shell checks | `exchange::sew` | native | oracle `sew` from IGES and BREP faces |
| `ShapeFix_Shape` and sewing of imperfect imports | `exchange::repair`, `occt-exchange repair` | partial | `scripts/oracle_repair.py` 29/29, `r16_repair.rs`: gaps, T-junctions, reversed faces and loops, missing seams of cylinder and cone bands, duplicate, small and sliver faces, within a stated tolerance. Overlapping faces are refused. Curved edges are not refitted, so a gap that leaves a vertex more than 1e-3 mm off one is refused when written |
| `BRepAlgoAPI_Section` | `exchange::section`, `write_step_curves` | partial | oracle, including a sheet against a box (probe). Curved tangential contact (sphere inside an equal cylinder) is refused |
| `BRepAlgoAPI_Cut` / `Fuse` / `Common` | `exchange::combine` | partial | see "Boolean coverage". An empty result is an error, not an empty shape |
| Write result, reread, compare counts | `exchange::write_shapes` | native | rereads and compares solid count and volume (1e-6) |
| `step-ocp section\|cut\|add\|intersect` | `occt-exchange section\|cut\|add\|intersect A B NEW.step` | native | oracle; same size limits, 120 s timeout, no overwrite |

## Geometry construction (`cad.py`)

| OCP operation | occt-rs equivalent | Status | Evidence and limits |
| --- | --- | --- | --- |
| Rational 4x4 `Geom_BSplineSurface` patch, `Segment` | `io::write_step_trimmed_nurbs`, then `exchange::load_bytes`; the sub-domain is the UV outer ring | native | probe: area equals OCCT within 3e-9 |
| Patch hole from 2D lines | `StepNurbsFace::holes` | native | probe, as above |
| `net_face`: any-degree NURBS with polygon and spline trim loops | `io::write_step_trimmed_nurbs` | native | probe, as above. Degree at most 25, 256 poles per axis, 64 faces |
| `Geom_BSplineCurve`, `Geom2d_BSplineCurve` | `geom::BSplineCurve3d`, `BSplineCurve2d` | native | probe |
| Circle and closed polygon profiles | `geom::Circle3d`, `topo::make_polygon_wire` | native | probe |
| Triangle mesh to planar faces | `bo::mesh_to_brep_solid` (closed), `topo::make_planar_face` + `io::write_brep` (loose) | partial | no facade entry. An open mesh gives a non-closed "solid", and its faceted STEP does not load |
| `gp_GTrsf` general affine | `topo::transform_solid` | partial | rigid, uniform and mirror are exact. After non-uniform scale or shear the solid cannot be written to STEP or BREP |
| `BRepPrimAPI_MakePrism` | `prim::MakeExtrusion` (`MakePrism` for polygons) | native | `oracle_sweeps.py`, `r11_sweep.rs`. Line, circle, arc and spline edges in any direction. One wire, no holes |
| `BRepPrimAPI_MakeRevol` | `prim::MakeRevolved` | native | `oracle_sweeps.py`, `r11_sweep.rs`. Any angle; section planar and parallel to the axis, not crossing it. Booleans refuse a partial turn of a sloped line that meets the axis (cone apex) |
| `BRepOffsetAPI_ThruSections` | `prim::MakeThruSections` | native | `oracle_sweeps.py`, `r11_loft.rs`. Ruled and smooth, polygon, circle and spline sections, to 1e-6 for the cases run. From 10 smooth sections on, faces between sections differ from OCCT by a few 1e-5 |
| `BRepOffsetAPI_MakePipeShell`, right corner, NURBS rail | `prim::MakePipeShell`, `Rail::placement` | native | `oracle_sweeps.py`, `r11_sweep.rs`. Line, arc and smooth spline rails, rotation-minimising or Frenet. Spline sweeps are B-splines within 1e-6 (reported). A corner next to an arc, a spline with corners and self-intersections are refused |
| `twist_rail` (`BRepAdaptor_CompCurve`, `GCPnts_UniformAbscissa`, loft) | `prim::MakeTwistedSweep` | native | `oracle_sweeps.py`, `r11_twist.rs`. Same stations and loft; agrees with OCCT to 4e-5 on a curved rail. Smooth spline or single line rails |
| `BRepExtrema_DistShapeShape` | `analysis::distance`, `PreparedShape::distance` (`solid_distance` stays mesh based) | native | 28 cases within 1e-7 of OCCT (`r13_oracle.rs`), with witnesses and supports. Analytic, NURBS and spline-sweep faces; other surfaces are refused |
| `BRepClass3d_SolidClassifier` | `analysis::classify_point`, `PreparedShape::classify` | native | 540 points agree with OCCT (`r13_oracle.rs`), same surfaces |
| `BRepAlgoAPI_Common` volume for contact or overlap | `exchange::combine(.., BooleanOp::Common)` | native | probe: contact and disjoint give "the boolean result is empty" |
| `Bnd_Box` median BVH | `analysis::interference_audit` | native | `r13_interference.rs`. Solids only; no CLI entry |

## Enclosure (`cad_enclosure.py`)

| OCP operation | occt-rs equivalent | Status | Evidence and limits |
| --- | --- | --- | --- |
| `MakeBox`, `MakeCylinder` | `prim::MakeBox`, `MakeCylinder` | native | probe |
| Polygon face and `MakePrism` | `prim::MakePrism` | native | probe |
| `gp_Trsf` translation | `topo::transform_solid` | native | probe |
| `BRepFilletAPI_MakeFillet` on box edges along one axis | `prim::MakeFilletPrism`, rotated if needed | native | probe: exact volume, and rim cut, slot cut and boss fuse are exact. Do not use `MakeRoundedRectPrism`, which is faceted |
| `BRepFilletAPI_MakeFillet`, `MakeChamfer`, other shapes or edge sets | `features::fillet_edges`, `chamfer_edges`, `blend_edges` | partial | `scripts/oracle_features.py`, `r14_*`. Constant size on selected edges and their tangent chains. Blends that are planes, cylinders, cones, spheres or tori are exact; closed loops on other surfaces get a B-spline within 2e-7 of the rolling ball. What fits neither is refused |
| Cut, fuse, common of these parts | `exchange::combine` (`boolean_solids_exact`) | native | probe (rounded walls, two-piece split) |
| Helix sweep of a trapezoid (M3 thread) | `prim::MakeThread` | native | `oracle_sweeps.py`, `r11_thread.rs`, `r11_export.rs`. B-spline flanks within 1e-7; screw and threaded post fuse and cut (release, about 20 s). One face per turn by default: a single face over 6 turns defeats the boolean |
| `BRepMesh_IncrementalMesh(.035, .29)` | `exchange::display_mesh` or `tessellate_solid` | partial | no angular deflection |
| STEP compound, reread, volume within 1e-5 | `exchange::write_shapes` | native | oracle multi-solid convert |
| Interference audit by common volume | `analysis::interference_audit` | native | `r13_interference.rs`: clearance, contact, overlap volume; a failed boolean is `Unknown` |

## Running Forma without Open CASCADE

`occt-forma` (`occt_rs::forma`) takes the place of the Python workers: the same
`job.json` in, the same result files out. `scripts/crosscheck_forma_worker.py`
sends 241 requests to both: 183 agree, 40 are refused by both and 18 differ for
a reason given with the case.

| Request | Status |
| --- | --- |
| import, `export`, `sew` | answered; mirrored or non-uniformly scaled B-Reps are refused |
| `precision` (booleans, surfaces, prisms, revolutions, lofts, pipes) | answered; results without volume or crossing themselves are refused where Open CASCADE returns them |
| `solid-gaps`, `intersection` | answered |
| `shell`, `shell-step`, `shell-audit` | refused as unsupported |
| Img2CAD models (`worker.py`) | not covered |

## Boolean coverage for imported solids

| Operands | Result |
| --- | --- |
| Planes, cylinders, cones, spheres, tori, fillets | matches OCCT (oracle) |
| NURBS, including analytic surfaces written as NURBS | matches OCCT (oracle) |
| Spline extrusion, spline revolution, spline loft | matches OCCT (oracle). A revolved spline cut takes about 1.5 s |
| Swept pipe (circle along a spline) | matches OCCT volume within 2e-9 (the areas OCCT integrates differ by up to 5e-5 on the spline face; fine meshes of both agree to 1e-6), a cut takes 2 to 4 s (probe) |
| Ellipse and parabola extrusion, ellipse revolution | matches OCCT (`r09_imported`, `wave29_ellipse_boolean`, `scripts/stress_boolean.py`, `scripts/oracle_ellipse_boolean.py`) |
| Offset surface of a free-form basis | refused |
| BREP output of a result on a near-cusp extrusion | refused: a p-curve cannot be fitted |
| Two overlapping solids inside one operand | refused |

## What still needs OCP

Non-uniform scaling, mirrored B-Rep export, variable-radius fillets, prisms or
revolutions of faces with holes, and Forma's shell requests and Img2CAD models.
