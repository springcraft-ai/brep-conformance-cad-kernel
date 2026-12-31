//! The cad-kernel adapter: answers the B-rep protocol's requests on stdin and stdout, so the
//! conformance suite can drive this kernel.

use std::f64::consts::TAU;
use std::process::ExitCode;
use std::sync::Arc;

use brep_protocol::{Refusal, model, model::Primitive, profile};
use cad_kernel::boolean::selected;
use cad_kernel::draft::{Draft, drafted};
use cad_kernel::exchange::{self, Fit, Why};
use cad_kernel::space::{cross, distance, dot};
use cad_kernel::{
    Affine, BSpline, Brep, Distances, Frame, Join, KernelError, Kind, Located, Op, Place, Profile,
    ProfileEdge, Rigid, Side, V, area, block, combined, cone, deleted, grown, normal_sweep, prism,
    revolve, rounded, screwed, shelled, shrunk, sphere, tolerance, torus, volume,
};

/// The contract's `10·ε`, within which a point names an edge or a face.
const ADDRESS: f64 = 1e-6;

/// The bar STEP's fitted curves are held to, mm: the suite's tolerance.
const STEP_FIT: f64 = 1e-7;

/// The mesher's angular deflection, radians: the value cad-kernel's own queries mesh with.
const ANGULAR: f64 = 0.2;

struct CadKernel;

/// The empty solid: cad-kernel says a result is empty by a B-rep with no faces.
fn empty() -> Brep {
    Brep::default()
}

fn is_empty(b: &Brep) -> bool {
    b.faces().is_empty()
}

/// cad-kernel's working tolerance for a solid: a part in 10⁹ of its size.
fn tol(b: &Brep) -> f64 {
    tolerance(b.size())
}

/// The motion taking a solid built about the world origin onto `frame`.
fn placement(f: &model::Frame) -> Result<Rigid, Refusal> {
    if dot(cross(f.x, f.y), f.z) < 0.0 {
        return Err(Refusal::invalid("a left-handed frame"));
    }
    Ok(Rigid {
        r: [0, 1, 2].map(|i| [f.x[i], f.y[i], f.z[i]]),
        t: f.origin,
    })
}

/// Where a profile is drawn: its points in space, and the plane's normal.
#[derive(Clone, Copy)]
enum Plane {
    /// The xy plane, facing z.
    Xy,
    /// A revolution's meridian: x out from the z axis, y along it.
    Meridian,
}

impl Plane {
    fn point(self, p: [f64; 2]) -> V {
        match self {
            Plane::Xy => [p[0], p[1], 0.0],
            Plane::Meridian => [p[0], 0.0, p[1]],
        }
    }

    /// The normal a loop counter-clockwise in the profile's own x and y turns about.
    fn normal(self) -> V {
        match self {
            Plane::Xy => [0.0, 0.0, 1.0],
            Plane::Meridian => [0.0, -1.0, 0.0],
        }
    }
}

/// The suite's profile as one of cad-kernel's, drawn in `plane`. cad-kernel reads a loop's edges in
/// any direction, each arc counter-clockwise about its frame's z, so a clockwise arc is the same
/// span read from its other end. A periodic spline is cad-kernel's B-spline on the same degree, knots and
/// points, over the same domain; cad-kernel reads a loop of one spline closing smoothly round.
fn sketch(p: &profile::Profile, plane: Plane) -> Result<Profile, Refusal> {
    let edge = |s: &profile::Seg| -> Result<ProfileEdge, Refusal> {
        match *s {
            profile::Seg::Line { a, b } => Ok(ProfileEdge::Line {
                a: plane.point(a),
                b: plane.point(b),
            }),
            profile::Seg::Arc {
                center,
                radius,
                start,
                sweep,
            } => {
                let frame =
                    Frame::new(plane.point(center), plane.normal(), plane.point([1.0, 0.0]));
                let span = if sweep.abs() >= TAU - 1e-12 {
                    None
                } else if sweep > 0.0 {
                    Some([start, start + sweep])
                } else {
                    Some([start + sweep, start])
                };
                Ok(ProfileEdge::Arc {
                    frame,
                    r: radius,
                    span,
                })
            }
            profile::Seg::Spline(ref sp) => {
                let poles = sp.ctrl.iter().map(|&c| plane.point(c)).collect();
                let b = BSpline::new(sp.degree, sp.knots.clone(), poles).map_err(refusal)?;
                Ok(ProfileEdge::Spline(Arc::new(b)))
            }
            profile::Seg::Conic { .. } => Err(Refusal::unsupported(
                "cad-kernel profiles have no conic segment",
            )),
            profile::Seg::Gn { .. } => Err(Refusal::unsupported(
                "cad-kernel profiles have no blend-section segment",
            )),
            _ => Err(Refusal::unsupported(
                "the adapter does not know this kind of profile segment",
            )),
        }
    };
    let loops = p
        .loops
        .iter()
        .map(|l| l.iter().map(edge).collect::<Result<Vec<_>, _>>())
        .collect::<Result<Vec<_>, _>>()?;
    if loops.is_empty() {
        return Err(Refusal::invalid("a profile with no loop"));
    }
    Ok(Profile {
        origin: [0.0; 3],
        normal: plane.normal(),
        loops,
        names: Vec::new(),
    })
}

/// Each primitive is built about the world origin and moved onto its frame.
fn make(p: &Primitive) -> Result<Brep, Refusal> {
    let z = [0.0, 0.0, 1.0];
    let o = [0.0; 3];
    let (b, frame) = match p {
        Primitive::Box { frame, size } => (block(o, *size), frame),
        Primitive::Cylinder {
            frame,
            radius,
            height,
        } => (cone(o, z, *radius, *radius, *height), frame),
        Primitive::Sphere { frame, radius } => (sphere(o, z, *radius), frame),
        Primitive::Torus {
            frame,
            major,
            minor,
        } => (torus(o, z, *major, *minor), frame),
        Primitive::Cone {
            frame,
            bottom,
            top,
            height,
        } => (cone(o, z, *bottom, *top, *height), frame),
        Primitive::Extrude {
            frame,
            profile,
            height,
        } => (prism(&sketch(profile, Plane::Xy)?, 0.0, *height), frame),
        Primitive::Revolve {
            frame,
            profile,
            angle,
        } => (
            revolve(&sketch(profile, Plane::Meridian)?, o, z, *angle),
            frame,
        ),
        Primitive::Screw {
            frame,
            profile,
            rise,
            angle,
        } => (
            screwed(
                &sketch(profile, Plane::Meridian)?,
                o,
                z,
                *angle,
                rise * angle,
            ),
            frame,
        ),
        _ => {
            return Err(Refusal::unsupported(
                "cad-kernel has no one call for this constructor",
            ));
        }
    };
    Ok(b.map_err(refusal)?.moved(&placement(frame)?))
}

/// The boolean of `a` and `b`, where neither is empty.
fn boolean(op: Op, a: &Brep, b: &Brep) -> Result<Brep, Refusal> {
    match (op, is_empty(a), is_empty(b)) {
        (_, false, false) => combined(a, b, op, 0.0).map_err(refusal),
        (Op::Union, _, true) | (Op::Cut, _, true) => Ok(a.clone()),
        (Op::Union, true, false) => Ok(b.clone()),
        _ => Ok(empty()),
    }
}

/// The edge of `b` each point lies on: the nearest by cad-kernel's own reading of a point onto an
/// edge, which must pass within `10·ε`.
fn edges_at(b: &Brep, points: &[model::Vec3]) -> Result<Vec<usize>, Refusal> {
    let located = Located::new(b, tol(b));
    points
        .iter()
        .map(|&p| {
            (0..b.edges().len())
                .map(|e| (located.nearest(e as u32, p).1, e))
                .filter(|(d, _)| *d <= ADDRESS)
                .min_by(|x, y| x.0.total_cmp(&y.0))
                .map(|(_, e)| e)
                .ok_or_else(|| Refusal::invalid(format!("no edge passes through {p:?}")))
        })
        .collect()
}

/// The face of `b` each point lies on: the one whose surface passes within `10·ε` of it, by the
/// foot cad-kernel reads the point onto, and that holds it. A point several faces hold, on an edge
/// or a vertex, is one the adapter does not choose for.
fn faces_at(b: &Brep, points: &[model::Vec3]) -> Result<Vec<usize>, Refusal> {
    let located = Located::new(b, tol(b));
    points
        .iter()
        .map(|&p| match faces_through(b, &located, p)[..] {
            [] => Err(Refusal::invalid(format!("no face passes through {p:?}"))),
            [fi] => Ok(fi),
            _ => Err(Refusal::unsupported(
                "a point on an edge or a vertex, where several faces meet",
            )),
        })
        .collect()
}

/// The faces of `b` whose surface passes within `10·ε` of `p`, by the foot cad-kernel reads the
/// point onto, and that hold it.
fn faces_through(b: &Brep, located: &Located, p: model::Vec3) -> Vec<usize> {
    (0..b.faces().len())
        .filter(|&fi| {
            let foot = b.faces()[fi].surface.point(located.uv(fi, p));
            distance(foot, p) <= ADDRESS && located.face_place(fi, p) != Place::Out
        })
        .collect()
}

/// A refusal for one of cad-kernel's errors, by its kind: a road of another kind than the one
/// asked for is one cad-kernel has not built, a shape cad-kernel shows does not exist (a ball wider
/// than its wall) an input with no answer, and anything else, a search that proved nothing, a
/// build past its budget and a kind newer than this adapter among them, a call that did not work.
fn refusal(e: KernelError) -> Refusal {
    match e.kind {
        Kind::Refused => Refusal::unsupported(e.msg),
        Kind::Impossible => Refusal::invalid(format!("{:?}: {}", e.kind, e.msg)),
        _ => Refusal::failed(format!("{:?}: {}", e.kind, e.msg)),
    }
}

/// `p ↦ M·p + t` for the rows `[M | t]`, by cad-kernel's affine map of a whole solid.
fn mapped(s: &Brep, m: [[f64; 4]; 3]) -> Result<Brep, Refusal> {
    let a =
        Affine::new(m.map(|r| [r[0], r[1], r[2]]), [m[0][3], m[1][3], m[2][3]]).map_err(refusal)?;
    Ok(s.mapped(&a))
}

impl brep_protocol::Kernel for CadKernel {
    type Solid = Brep;

    fn name(&self) -> String {
        "cad-kernel".into()
    }

    fn version(&self) -> String {
        "0.45.2".into()
    }

    /// cad-kernel's tolerance is relative, a part in 10⁹ of a solid's size; at the 100 mm the
    /// suite's solids stay within, that is 1e-7 mm.
    fn tolerance(&self) -> f64 {
        tolerance(100.0)
    }

    fn configuration(&self) -> String {
        format!("mesh angular deflection {ANGULAR} rad, STEP curves fitted within {STEP_FIT} mm")
    }

    fn make(&mut self, p: &Primitive) -> Result<Brep, Refusal> {
        make(p)
    }

    fn union(&mut self, a: &Brep, b: &Brep) -> Result<Brep, Refusal> {
        boolean(Op::Union, a, b)
    }

    fn intersection(&mut self, a: &Brep, b: &Brep) -> Result<Brep, Refusal> {
        boolean(Op::Common, a, b)
    }

    fn difference(&mut self, a: &Brep, b: &Brep) -> Result<Brep, Refusal> {
        boolean(Op::Cut, a, b)
    }

    /// cad-kernel's Boolean of many solids at once, each cell kept where any operand holds it.
    fn union_all(&mut self, solids: &[&Brep]) -> Result<Brep, Refusal> {
        let solids: Vec<&Brep> = solids.iter().copied().filter(|s| !is_empty(s)).collect();
        match solids[..] {
            [] => Ok(empty()),
            [s] => Ok(s.clone()),
            _ => {
                let t = solids.iter().map(|s| tol(s)).fold(0.0, f64::max);
                let keep = |m: &[bool]| m.iter().any(|&x| x);
                Ok(selected(&solids, &keep, t).map_err(refusal)?.brep)
            }
        }
    }

    /// cad-kernel's Boolean of many solids at once, each cell kept where the target holds it and
    /// no tool does.
    fn difference_all(&mut self, target: &Brep, tools: &[&Brep]) -> Result<Brep, Refusal> {
        if is_empty(target) {
            return Ok(empty());
        }
        let mut operands = vec![target];
        operands.extend(tools.iter().copied().filter(|s| !is_empty(s)));
        if operands.len() == 1 {
            return Ok(target.clone());
        }
        let t = operands.iter().map(|s| tol(s)).fold(0.0, f64::max);
        let keep = |m: &[bool]| m[0] && !m[1..].iter().any(|&x| x);
        Ok(selected(&operands, &keep, t).map_err(refusal)?.brep)
    }

    fn volume(&mut self, s: &Brep) -> Result<f64, Refusal> {
        Ok(volume(s))
    }

    /// The boundary's area: cad-kernel measures it face by face.
    fn area(&mut self, s: &Brep) -> Result<f64, Refusal> {
        Ok(s.faces().iter().map(|f| area(s, f)).sum())
    }

    fn check(&mut self, s: &Brep) -> Result<Vec<String>, Refusal> {
        if is_empty(s) {
            return Ok(Vec::new());
        }
        Ok(match s.check(tol(s)) {
            Ok(()) => Vec::new(),
            Err(e) => vec![format!("{:?}: {}", e.kind, e.msg)],
        })
    }

    fn classify(&mut self, s: &Brep, points: &[model::Vec3]) -> Result<Vec<model::Side>, Refusal> {
        if is_empty(s) {
            return Ok(vec![model::Side::Out; points.len()]);
        }
        let located = Located::new(s, tol(s));
        Ok(points
            .iter()
            .map(|&p| match located.solid_place(p) {
                Place::In => model::Side::In,
                Place::On => model::Side::On,
                Place::Out => model::Side::Out,
            })
            .collect())
    }

    /// cad-kernel's proved nearest point of the boundary, with its distance signed by the side of
    /// the solid the point stands on: the point itself where cad-kernel says the solid holds it,
    /// that boundary point where it says the point stands outside.
    fn closest(&mut self, s: &Brep, points: &[model::Vec3]) -> Result<Vec<model::Vec3>, Refusal> {
        if is_empty(s) {
            return Err(Refusal::invalid("an empty solid has no point"));
        }
        let distances = Distances::new(s.clone(), tol(s), tol(s)).map_err(refusal)?;
        points
            .iter()
            .map(|&p| match distances.nearest(p) {
                Some(n) if n.signed < 0.0 => Ok(p),
                Some(n) => Ok(n.at),
                None => Err(Refusal::failed(format!(
                    "cad-kernel proved no side of the solid for {p:?}"
                ))),
            })
            .collect()
    }

    fn transform(&mut self, s: &Brep, matrix: [[f64; 4]; 3]) -> Result<Brep, Refusal> {
        mapped(s, matrix)
    }

    fn affine(&mut self, s: &Brep, matrix: [[f64; 4]; 3]) -> Result<Brep, Refusal> {
        mapped(s, matrix)
    }

    fn fillet(&mut self, s: &Brep, edges: &[model::Vec3], radius: f64) -> Result<Brep, Refusal> {
        if is_empty(s) {
            return Err(Refusal::invalid("nothing to fillet"));
        }
        let found = edges_at(s, edges)?;
        rounded(s, &found, radius, tol(s)).map_err(refusal)
    }

    /// Every point within `d` of the solid: cad-kernel's growth with round joins, or its
    /// shrinking where `d` is negative.
    fn offset(&mut self, s: &Brep, d: f64) -> Result<Brep, Refusal> {
        if is_empty(s) {
            return Ok(empty());
        }
        let r = if d < 0.0 {
            shrunk(s, -d, Join::Round)
        } else {
            grown(s, d, Join::Round)
        };
        r.map_err(refusal)
    }

    /// The wall every point of the solid within `t` of its other faces: cad-kernel's hollowing
    /// inward, with round joins.
    fn shell(&mut self, s: &Brep, open: &[model::Vec3], t: f64) -> Result<Brep, Refusal> {
        if is_empty(s) {
            return Err(Refusal::invalid("nothing to shell"));
        }
        let found = faces_at(s, open)?;
        shelled(s, &found, t, Side::In, Join::Round).map_err(refusal)
    }

    /// cad-kernel sweeps one face along its normal per call: a face swept from 0 to `t`, or from
    /// `t` to 0 where it is negative.
    fn thicken(&mut self, s: &Brep, faces: &[model::Vec3], t: f64) -> Result<Brep, Refusal> {
        if is_empty(s) {
            return Err(Refusal::invalid("nothing to thicken"));
        }
        let [fi] = faces_at(s, faces)?[..] else {
            return Err(Refusal::unsupported(
                "cad-kernel sweeps one face along its normal per call, not several at once",
            ));
        };
        let span = if t < 0.0 { [t, 0.0] } else { [0.0, t] };
        normal_sweep(s, fi, span).map_err(refusal)
    }

    /// cad-kernel's deletion of faces, the faces round them run on until they close the gap.
    fn delete_faces(&mut self, s: &Brep, faces: &[model::Vec3]) -> Result<Brep, Refusal> {
        if is_empty(s) {
            return Err(Refusal::invalid("an empty solid has no face to delete"));
        }
        let found = faces_at(s, faces)?;
        deleted(s, &found, tol(s)).map_err(refusal)
    }

    /// cad-kernel's faces drafted: each turned about where it crosses the plane through `origin`
    /// square to `pull` until it leans `angle` from the pull, into the material as it rises along
    /// it, the faces round it run on or trimmed to meet it. Every face pulled one way, not parted
    /// at the plane.
    fn draft(
        &mut self,
        s: &Brep,
        faces: &[model::Vec3],
        origin: model::Vec3,
        pull: model::Vec3,
        angle: f64,
    ) -> Result<Brep, Refusal> {
        if is_empty(s) {
            return Err(Refusal::invalid("an empty solid has no face to draft"));
        }
        let found = faces_at(s, faces)?;
        let draft = Draft {
            pull,
            neutral: origin,
            angle,
            parted: false,
        };
        drafted(s, &found, &draft, tol(s)).map_err(refusal)
    }

    /// The balance point from cad-kernel's moments of the solid about the origin: its first
    /// moments over its volume.
    fn centroid(&mut self, s: &Brep) -> Result<Option<model::Vec3>, Refusal> {
        if is_empty(s) {
            return Ok(None);
        }
        let want = std::array::from_fn(|k| k < 4);
        let m = cad_kernel::props::moments(s, [0.0; 3], 1.0, want);
        Ok(Some([m[1] / m[0], m[2] / m[0], m[3] / m[0]]))
    }

    /// cad-kernel's outward normal of the one face a point lies on, read on that face's own
    /// stretch of its surface.
    fn normal(
        &mut self,
        s: &Brep,
        points: &[model::Vec3],
    ) -> Result<Vec<Option<model::Vec3>>, Refusal> {
        if is_empty(s) {
            return Ok(vec![None; points.len()]);
        }
        let located = Located::new(s, tol(s));
        points
            .iter()
            .map(|&p| match faces_through(s, &located, p)[..] {
                [] => Ok(None),
                [fi] => Ok(located.outward(fi, p)),
                _ => Err(Refusal::unsupported(
                    "a point on an edge or a vertex, where several faces meet",
                )),
            })
            .collect()
    }

    fn mesh(&mut self, s: &Brep, tolerance: f64) -> Result<brep_protocol::Mesh, Refusal> {
        if is_empty(s) {
            return Ok(brep_protocol::Mesh::default());
        }
        let m = cad_kernel::mesh(s, tolerance, ANGULAR).map_err(refusal)?;
        Ok(brep_protocol::Mesh::new(m.pts, m.tris))
    }

    fn write_step(&mut self, s: &Brep) -> Result<String, Refusal> {
        if is_empty(s) {
            return Err(Refusal::invalid("an empty solid has no STEP"));
        }
        exchange::write(s, "solid", tol(s), Fit::Within(STEP_FIT)).map_err(refusal)
    }

    /// cad-kernel's STEP reader. It gives each solid of a file as a solid of its own, so a file of
    /// several is one it does not read as one set.
    fn read_step(&mut self, text: &str) -> Result<Brep, Refusal> {
        let mut solids = exchange::read(text).map_err(|e| match e.why {
            Why::Unsupported => Refusal::unsupported(e.to_string()),
            Why::Malformed | Why::Empty | Why::Open | Why::NotManifold => {
                Refusal::invalid(e.to_string())
            }
            _ => Refusal::failed(e.to_string()),
        })?;
        match solids.len() {
            1 => Ok(solids.remove(0).brep),
            _ => Err(Refusal::unsupported(
                "cad-kernel reads each solid of a file as one of its own, not the file's solids as one set",
            )),
        }
    }

    /// What cad-kernel 0.45 has one call of the protocol's shape for. Left out with the operations
    /// it does not have: the chamfers, since its flat along an edge is the piece a chamfer cuts
    /// away and not the solid chamfered, and the bounding box, since its box round a solid is
    /// never smaller than it where the protocol asks for the least one, and the inertia, since its
    /// moments are about a point given it and the centroid takes a call of its own.
    fn supports(&self) -> Vec<String> {
        [
            "box",
            "cylinder",
            "sphere",
            "torus",
            "cone",
            "extrude",
            "revolve",
            "screw",
            "union",
            "intersection",
            "difference",
            "union_all",
            "difference_all",
            "fillet",
            "offset",
            "thicken",
            "shell",
            "write_step",
            "read_step",
            "delete_faces",
            "draft",
            "centroid",
            "volume",
            "area",
            "classify",
            "closest",
            "normal",
            "check",
            "mesh",
            "transform",
            "affine",
        ]
        .map(String::from)
        .to_vec()
    }
}

fn main() -> ExitCode {
    match brep_protocol::serve(&mut CadKernel) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}
