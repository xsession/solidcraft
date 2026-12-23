//! Studies of the loaded model: a study whose geometry is the design itself, not a case copy.
//!
//! A [`ModelLink`] names the design's bodies by name and the faces that carry boundary
//! conditions by their persistent face names. The case is built from the design as it is when
//! the user builds or runs: the engine tessellates the bodies (the solver's input only) and
//! resolves every named face with exact geometry into a [`ResolvedFace`]; [`build`] then makes
//! the case. Nothing here evaluates geometry, so it stays portable.
//!
//! Phase 1 uses only what the companion solver takes today: bodies become voxelised surface
//! bodies or grid blocks, and a condition sits on one of the six faces of the domain. A model
//! face that lies on the domain boundary gives its role to that domain face; any other face is
//! refused with the reason, never moved to the nearest domain face.
use cad_geom::det::DetMath as _;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use sha2::{Digest, Sha256};

use crate::case_scene::{self, ImportOptions, PATCHES, Representation, RoleInput, index3};
use crate::{Error, Result};
use serde_json::json;

/// The finest mesh level, and the one that gives the automatic cell size.
pub const MAX_MESH_LEVEL: u8 = 7;
pub const AUTOMATIC_MESH_LEVEL: u8 = 3;

/// How much a mesh level scales the automatic cell size.
pub fn cell_scale(level: u8) -> f64 {
    2f64.det_powf((f64::from(AUTOMATIC_MESH_LEVEL) - f64::from(level)) / 2.0)
}

/// Most bodies a study may name.
pub const MAX_BODIES: usize = 256;
/// Most faces with a condition.
pub const MAX_OPENINGS: usize = 64;

/// Where the fluid is.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Analysis {
    /// Inside the model (an enclosure or duct): the domain is the bodies' box, and the bodies'
    /// walls bound the fluid. Domain faces without a condition are walls.
    #[default]
    Internal,
    /// Around the model: the domain is the bodies' box plus `margin_mm` on every side, and
    /// the domain faces keep the roles the case gives them (a wind-tunnel inlet and outlet).
    External,
}

/// A face of the design by its persistent name, so it follows the face through model edits.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FaceRef {
    pub body: String,
    pub face: String,
}

/// What a face with a condition does.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum OpeningRole {
    /// Uniform inflow at `speed_m_per_s` along the inward normal.
    Inlet {
        speed_m_per_s: f64,
    },
    /// Fixed kinematic pressure (m²/s², 0 for ambient).
    Outlet {
        pressure_m2_per_s2: f64,
    },
    Wall,
    Symmetry,
}

impl OpeningRole {
    fn role(self) -> RoleInput {
        match self {
            Self::Inlet { speed_m_per_s } => RoleInput::Inlet { speed: speed_m_per_s },
            Self::Outlet { pressure_m2_per_s2 } => RoleInput::Outlet { pressure: pressure_m2_per_s2 },
            Self::Wall => RoleInput::Wall,
            Self::Symmetry => RoleInput::Symmetry,
        }
    }
}

/// A named condition on a face of the model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Opening {
    pub name: String,
    pub face: FaceRef,
    pub role: OpeningRole,
}

/// What a local refinement splits the cells around.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum RefineTarget {
    Body {
        body: String,
    },
    Face {
        face: FaceRef,
    },
    /// A box of the design (mm), such as one solution-adaptive refinement gives.
    Region {
        low_mm: [f64; 3],
        high_mm: [f64; 3],
    },
}

/// Smaller cells around a body or a face of the model: every cell whose span overlaps the
/// target's box, plus `margin_cells` cells, is split into `factor` along each axis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Refinement {
    pub name: String,
    pub target: RefineTarget,
    pub factor: usize,
    #[serde(default)]
    pub margin_cells: f64,
}

/// What a goal of a model study monitors.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ModelGoalKind {
    /// Volume flow out through a face of the model, m³/s.
    FaceVolumeFlow,
    /// Area-weighted static pressure on a face of the model, Pa.
    FaceMeanPressure,
    /// Static pressure at a point of the fluid, Pa.
    PointPressure,
    /// Arithmetic of other goals (`+ - * /`, parentheses, numbers and goal names).
    Equation,
    /// Highest temperature of a body, K (heat transfer).
    BodyMaxTemperature,
    /// Volume-mean temperature of a body, K (heat transfer).
    BodyMeanTemperature,
    /// Temperature at a point, K (heat transfer).
    PointTemperature,
    /// Over the whole fluid: largest and mean speed, m/s, and largest, smallest and mean
    /// static pressure, Pa (companion 0.16.0, `goals_v3`).
    GlobalMaxSpeed,
    GlobalMeanSpeed,
    GlobalMaxPressure,
    GlobalMinPressure,
    GlobalMeanPressure,
    /// Over the whole fluid or every solid: largest and mean fluid temperature and largest
    /// solid temperature, K (heat transfer).
    GlobalMaxFluidTemperature,
    GlobalMeanFluidTemperature,
    GlobalMaxSolidTemperature,
}

impl ModelGoalKind {
    /// Whether the goal reads temperatures.
    pub fn thermal(self) -> bool {
        matches!(
            self,
            Self::BodyMaxTemperature
                | Self::BodyMeanTemperature
                | Self::PointTemperature
                | Self::GlobalMaxFluidTemperature
                | Self::GlobalMeanFluidTemperature
                | Self::GlobalMaxSolidTemperature
        )
    }
}

/// A monitored quantity of a model study.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelGoal {
    /// Letters, digits and underscores, starting with a letter (equations name goals).
    pub name: String,
    pub kind: ModelGoalKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub face: Option<FaceRef>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub point_mm: Option<[f64; 3]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub expression: Option<String>,
    /// The body of a body goal.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub body: Option<String>,
}

/// A fan blowing into the domain through a face of the model on the domain boundary, following
/// its pressure-flow curve against an outlet (the companion's external fan, `fan_curve_v1`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelFan {
    pub name: String,
    pub face: FaceRef,
    /// `[volume flow m³/s, pressure rise Pa]`, flow strictly increasing, pressure strictly
    /// decreasing, 2 to 64 points.
    pub curve: Vec<[f64; 2]>,
    /// The curve's pressure is total (static plus dynamic at the fan face), not static.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub total_pressure: bool,
}

impl ModelFan {
    fn validate(&self) -> Result<()> {
        text(&self.name, "a fan name")?;
        text(&self.face.body, "a body name")?;
        text(&self.face.face, "a face name")?;
        let ok = (2..=64).contains(&self.curve.len())
            && self.curve.iter().all(|[q, p]| q.is_finite() && p.is_finite() && *q >= 0.0 && *p >= 0.0)
            && self.curve.windows(2).all(|w| w[1][0] > w[0][0] && w[1][1] < w[0][1]);
        if !ok {
            return Err(bad(format!(
                "{}: a fan curve has 2 to 64 points of flow (m³/s) and pressure rise (Pa), at least 0, with flow rising and pressure falling",
                self.name
            )));
        }
        Ok(())
    }
}

/// What a thermal condition on a face on the domain boundary does.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum ThermalFace {
    Adiabatic,
    Temperature { temperature_k: f64 },
    HeatFlux { w_per_m2: f64 },
    Convection { h_w_per_m2_k: f64, ambient_k: f64 },
}

/// The material and the power of a body of the model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BodyHeat {
    pub body: String,
    /// Isotropic thermal conductivity, W/(m·K).
    pub conductivity_w_per_m_k: f64,
    /// Heat released evenly in the body, W.
    #[serde(default)]
    pub power_w: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub density_kg_per_m3: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub specific_heat_j_per_kg_k: Option<f64>,
    /// The temperature the body must stay below, K (reported as a margin).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_temperature_k: Option<f64>,
}

/// Heat released on a face of the model, W (companion 0.15.0, `face_heat_sources_v1`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FaceHeat {
    pub name: String,
    pub face: FaceRef,
    pub power_w: f64,
}

/// A thermal condition on a face of the model that lies on the domain boundary.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FaceThermal {
    pub name: String,
    pub face: FaceRef,
    pub condition: ThermalFace,
}

/// The fluid's thermal properties; air at room temperature by default.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct FluidHeat {
    pub specific_heat_j_per_kg_k: f64,
    pub conductivity_w_per_m_k: f64,
}

impl Default for FluidHeat {
    fn default() -> Self {
        Self { specific_heat_j_per_kg_k: 1006.0, conductivity_w_per_m_k: 0.0257 }
    }
}

fn room_temperature() -> f64 {
    293.15
}

/// Heat transfer in a study of the model: the bodies conduct heat (conjugate heat transfer),
/// with their materials and power, heat sources on faces, and thermal conditions on the
/// faces on the domain boundary. Bodies without a material get the starter one (1 W/(m·K)).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelHeat {
    #[serde(default)]
    pub fluid: FluidHeat,
    /// The temperature of the fluid flowing in, K.
    #[serde(default = "room_temperature")]
    pub inflow_temperature_k: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub materials: Vec<BodyHeat>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub face_sources: Vec<FaceHeat>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub face_conditions: Vec<FaceThermal>,
    /// Natural convection: the temperature drives the flow (two-way, Boussinesq; companion
    /// 0.6.0, `natural_convection_v1`). None: heat is solved on the settled flow.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub buoyancy: Option<ModelBuoyancy>,
    /// Heat an optical study's light or an antenna study's waves leave in the bodies, beside
    /// their own power.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub light: Option<LightHeat>,
}

/// The heat a run of an optical study (absorbed light) or an antenna study (losses of the radio
/// waves) found in the bodies.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LightHeat {
    /// The optical or antenna study and its run the powers were taken from.
    pub study: String,
    pub run_id: String,
    /// W per body, by the body's name in a case (`case_scene::part_name`).
    pub absorbed_w: std::collections::BTreeMap<String, f64>,
}

/// Natural convection in a study of the model: warmer fluid is lighter by
/// `expansion_per_k × (T − reference)` of its density, and gravity lifts it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelBuoyancy {
    /// m/s², in the design's axes (Z is up: `[0, 0, -9.81]`).
    pub gravity_m_per_s2: [f64; 3],
    /// 1/K; for air (an ideal gas) one over its absolute temperature, 3.41e-3 at 20 °C.
    pub expansion_per_k: f64,
    /// The temperature the fluid has its own density at, K; none: the inflow temperature.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference_temperature_k: Option<f64>,
}

impl ModelBuoyancy {
    /// Air at 20 °C under the design's gravity, Z up.
    pub const AIR: ModelBuoyancy =
        ModelBuoyancy { gravity_m_per_s2: [0.0, 0.0, -9.81], expansion_per_k: 1.0 / 293.15, reference_temperature_k: None };

    fn validate(&self) -> Result<()> {
        let g = self.gravity_m_per_s2;
        if !g.iter().all(|v| v.is_finite()) || g.iter().map(|v| v * v).sum::<f64>().sqrt() > 1000.0 {
            return Err(bad("gravity is a finite vector of at most 1000 m/s²"));
        }
        if !(self.expansion_per_k.is_finite() && self.expansion_per_k > 0.0 && self.expansion_per_k < 1.0) {
            return Err(bad("the expansion coefficient is above 0 and below 1 per kelvin"));
        }
        if self.reference_temperature_k.is_some_and(|t| !(t.is_finite() && t > 0.0 && t < 1e4)) {
            return Err(bad("the reference temperature is in kelvin, above 0 and below 10 000"));
        }
        Ok(())
    }
}

impl Default for ModelHeat {
    fn default() -> Self {
        Self {
            fluid: FluidHeat::default(),
            inflow_temperature_k: room_temperature(),
            materials: Vec::new(),
            face_sources: Vec::new(),
            face_conditions: Vec::new(),
            buoyancy: None,
            light: None,
        }
    }
}

/// The starter solid material: what a body without a material conducts, W/(m·K).
pub const STARTER_CONDUCTIVITY: f64 = 1.0;

fn positive(value: f64) -> bool {
    value.is_finite() && value > 0.0
}

impl ModelHeat {
    fn validate(&self) -> Result<()> {
        if !(positive(self.fluid.specific_heat_j_per_kg_k) && positive(self.fluid.conductivity_w_per_m_k)) {
            return Err(bad("the fluid's specific heat and conductivity must be positive"));
        }
        if !(positive(self.inflow_temperature_k) && self.inflow_temperature_k < 1e4) {
            return Err(bad("the inflow temperature is in kelvin, above 0 and below 10 000"));
        }
        if let Some(b) = &self.buoyancy {
            b.validate()?;
        }
        if let Some(light) = &self.light
            && (light.absorbed_w.len() > MAX_BODIES || !light.absorbed_w.values().all(|w| w.is_finite() && (0.0..=1e9).contains(w)))
        {
            return Err(bad(format!("light warms at most {MAX_BODIES} bodies, each by 0 to 1e9 W")));
        }
        if self.materials.len() > MAX_BODIES || self.face_sources.len() > MAX_OPENINGS || self.face_conditions.len() > MAX_OPENINGS {
            return Err(Error::Limit(format!(
                "a model study has at most {MAX_BODIES} materials and {MAX_OPENINGS} heat sources and thermal conditions"
            )));
        }
        let mut bodies = std::collections::BTreeSet::new();
        for m in &self.materials {
            text(&m.body, "a body name")?;
            if !bodies.insert(m.body.as_str()) {
                return Err(bad(format!("{} has two materials", m.body)));
            }
            let optional = |v: Option<f64>| v.is_none_or(positive);
            if !(positive(m.conductivity_w_per_m_k) && m.conductivity_w_per_m_k < 1e5)
                || !(m.power_w.is_finite() && m.power_w >= 0.0)
                || !optional(m.density_kg_per_m3)
                || !optional(m.specific_heat_j_per_kg_k)
                || !optional(m.max_temperature_k)
            {
                return Err(bad(format!(
                    "{}: conductivity must be positive (below 1e5), power at least 0, density, specific heat and the limit positive",
                    m.body
                )));
            }
        }
        let mut names = std::collections::BTreeSet::new();
        for source in &self.face_sources {
            text(&source.name, "a heat source name")?;
            text(&source.face.body, "a body name")?;
            text(&source.face.face, "a face name")?;
            if !names.insert(source.name.as_str()) {
                return Err(bad(format!("two heat sources or thermal conditions are named {}", source.name)));
            }
            if !(source.power_w.is_finite() && source.power_w.abs() <= 1e9) {
                return Err(bad(format!("{}: the power must be finite", source.name)));
            }
        }
        for condition in &self.face_conditions {
            text(&condition.name, "a thermal condition name")?;
            text(&condition.face.body, "a body name")?;
            text(&condition.face.face, "a face name")?;
            if !names.insert(condition.name.as_str()) {
                return Err(bad(format!("two heat sources or thermal conditions are named {}", condition.name)));
            }
            let ok = match condition.condition {
                ThermalFace::Adiabatic => true,
                ThermalFace::Temperature { temperature_k } => positive(temperature_k),
                ThermalFace::HeatFlux { w_per_m2 } => w_per_m2.is_finite(),
                ThermalFace::Convection { h_w_per_m2_k, ambient_k } => positive(h_w_per_m2_k) && positive(ambient_k),
            };
            if !ok {
                return Err(bad(format!("{}: temperatures are positive kelvin, the flux finite and the coefficient positive", condition.name)));
            }
        }
        Ok(())
    }
}

/// Most refinements and goals a model study holds.
pub const MAX_REFINEMENTS: usize = 16;
pub const MAX_GOALS: usize = 32;

/// What a model study takes from the design.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelLink {
    #[serde(default)]
    pub analysis: Analysis,
    /// Bodies of the design in the study; empty means every body.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bodies: Vec<String>,
    /// A part selection of the project (`parts`) whose bodies the study uses, worked out again
    /// at every build; with it, `bodies` is empty.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub selection: Option<String>,
    /// Space around the bodies on every side, for an external analysis.
    #[serde(default)]
    pub margin_mm: f64,
    /// Cell size; by default chosen from the bodies (see `case_scene::import_components`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_mm: Option<f64>,
    /// Without `cell_mm`: how fine the automatic grid is, 1 (coarsest) to 7; 3 is the automatic
    /// size, and each level makes the cells √2 times smaller (`cell_scale`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh_level: Option<u8>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub openings: Vec<Opening>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub refinements: Vec<Refinement>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub goals: Vec<ModelGoal>,
    /// Keep the fluid part of the cells the bodies cut, instead of a staircase of whole cells
    /// (companion 0.14.0, `cut_cells_v1`).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub cut_cells: bool,
    /// Heat transfer; none for a flow-only study.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heat: Option<ModelHeat>,
    /// A fan on a face of the model on the domain boundary.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fan: Option<ModelFan>,
    /// Bodies that stand for fans inside the domain: their cells blow along a direction by a
    /// pressure–flow curve (companion 0.12.0, `internal_fans_v1`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub internal_fans: Vec<ModelInternalFan>,
    /// Regions around bodies that turn (a rotating frame, MRF): the walls of the bodies inside
    /// turn with them (companion 0.11.0, `rotating_regions_v1`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub rotating: Vec<ModelRotating>,
    /// Bodies that are porous zones (a catalyst brick, a filter, a heat sink's fin block taken
    /// as a whole) rather than solid walls (companion 0.4.0, `porous_blocks_v1`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub porous: Vec<ModelPorous>,
    /// The fluid and how long the run simulates; none keeps the template's (studies made before
    /// it existed).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flow: Option<ModelFlow>,
    /// Close every grid face a body's surface crosses between two fluid cells, so walls thinner
    /// than a cell stay walls (lumped plates) and an enclosure keeps only its real openings.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub close_thin_walls: bool,
    /// Run the flow on a graphics card, on a lattice this many times finer than the grid along
    /// each axis, 1 to 16 (companion `gpu_lattice_flow_v1`). None: the processor's solver.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gpu_refine: Option<u8>,
    /// The air around an external study: a breeze, open sides and a floor.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub surroundings: Option<crate::environment::ModelSurroundings>,
    /// Dust in the air, followed to where it settles (companion 0.19.0, `dust_deposition_v1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dust: Option<crate::environment::ModelDust>,
    /// High-voltage wires and the collectors their ions land on: the ions push the air (an
    /// ionic thruster or levitator; companion `ionic_wind_v1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ion_wind: Option<crate::ion_wind::ModelIonWind>,
    /// The year of conditions the study works through.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub climate: Option<crate::environment::ModelClimate>,
    /// A study made for one condition of another study's climate: that study's id and the
    /// condition, which sets the air's temperature, the breeze and the dust here.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub condition: Option<(String, crate::environment::ClimateCondition)>,
    /// Sound sources, microphones and the air of an acoustic study (`acoustics`); none for a
    /// flow study.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub acoustics: Option<crate::acoustics::ModelAcoustics>,
    /// Light sources, receivers, detector planes and surfaces of an optical study (`optics`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub optics: Option<crate::optics::ModelOptics>,
    /// Materials, supports, forces and measuring points of a vibration study (`vibration`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub vibration: Option<crate::vibration::ModelVibration>,
    /// The band, materials, ports and probes of an antenna study (`antenna`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub antenna: Option<crate::antenna::ModelAntenna>,
    /// The digest of the model input the case was last built from. Another digest now means
    /// the design changed since, and the case must be built again before a run.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub built_from: Option<String>,
}

/// The finest lattice a graphics card runs: this many lattice cells per grid cell along each axis.
pub const MAX_GPU_REFINE: u8 = 16;

/// The fastest an internal fan may be said to turn, rpm.
pub const MAX_FAN_RPM: f64 = 100_000.0;

/// A body of the design that stands for a fan inside the domain: the cells covering it become
/// fluid that the fan drives along `direction` (`+x` … `-z`) by `curve`, (volume flow m³/s,
/// pressure rise Pa) points with rising flow and falling pressure.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelInternalFan {
    /// Letters, digits and underscores.
    pub name: String,
    pub body: String,
    pub direction: String,
    pub curve: Vec<[f64; 2]>,
    /// The speed the fan turns at, rpm, which its curve is for (positive by the right-hand rule
    /// about the axis it blows along). The air leaving the fan turns with it, as much as its
    /// pressure rise takes at that speed (Euler's turbomachine relation, `internal_fan_swirl_v1`),
    /// and playing a run back turns its body at this speed. The flow through it is the curve's.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rpm: Option<f64>,
}

/// A region turning about an axis through the middle of its bodies' box: the cells covering
/// the bodies and `margin_cells` more, kept a cell off the domain's boundary.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelRotating {
    /// Letters, digits and underscores.
    pub name: String,
    pub bodies: Vec<String>,
    /// 0: x, 1: y, 2: z; positive `rpm` turns by the right-hand rule.
    pub axis: u8,
    pub rpm: f64,
    #[serde(default)]
    pub margin_cells: usize,
    /// Inner and outer radius (mm) from the axis between which the region turns: a rotor ring
    /// with a still bore inside it and a still housing around it (companion 0.19.0,
    /// `rotating_rings_v1`). Absent: the whole block turns. Omitted when absent, so older
    /// designs save unchanged.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub radii_mm: Option<[f64; 2]>,
    /// Move the parts through the air step by step, a transient run whose wakes and vortices
    /// travel through the still air around the rotor, instead of standing them still in a
    /// turning frame (companion `turning_parts_v1`). Such a run solves the flow alone, with a
    /// turbulence model (LES) and a series of frames for playback; heat needs the frame.
    /// Omitted when off, so older designs save unchanged.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub turning: bool,
}

/// A body of the design taken as a porous zone: the cells whose centres lie in its exact box
/// resist the flow through them by Darcy and Forchheimer, the pressure falling by
/// (μ·D·u + ½·ρ·C·|u|·u) per metre.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelPorous {
    pub body: String,
    /// Darcy coefficient D = 1/K, 1/m² (the inverse of the permeability).
    pub viscous_resistance_per_m2: f64,
    /// Forchheimer coefficient C, 1/m.
    pub inertial_resistance_per_m: f64,
    /// Heat the body gives to the air through it, W, with heat on: a finned heat exchanger (an
    /// oil cooler, a radiator) whose fins are finer than the grid, taken whole.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub power_w: Option<f64>,
}

/// The fluid of a study of the model and how long its run simulates.
///
/// The time step follows from the smallest cell, the fastest expected speed and the viscosity
/// (Courant u·dt·Σ1/h ≤ 0.4 with twice the fastest inflow, and diffusion ν·dt·Σ1/h² ≤ 0.4), and
/// the run takes as many steps as reach `end_time_s`, up to the step limit. With
/// `converge_tolerance` the run stops early once every goal changed by at most that share of
/// its scale between evaluation windows, so a steady result does not run on for nothing.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelFlow {
    /// m²/s; air at 20 °C is 1.5e-5, water 1.0e-6.
    pub kinematic_viscosity_m2_per_s: f64,
    /// kg/m³: turns the solver's kinematic pressure into pascals in goals and reports.
    pub density_kg_per_m3: f64,
    /// Simulated time, s.
    pub end_time_s: f64,
    /// Stop once every goal settles to this share of its scale (none: run to the end).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub converge_tolerance: Option<f64>,
    /// The time step, s, in place of the automatic one, which is cautious (a tenth of the
    /// Courant limit at twice the inflow speed): a longer step reaches a large, slow device's
    /// settled flow within the run's step limit. A rotating region still shortens it to turn
    /// 0.1 rad a step. None: automatic. Omitted when none, so older designs save unchanged.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub time_step_s: Option<f64>,
}

impl ModelFlow {
    /// Air at 20 °C, two seconds, stopping once the goals settle to 0.1 %.
    pub const AIR: ModelFlow = ModelFlow {
        kinematic_viscosity_m2_per_s: 1.5e-5,
        density_kg_per_m3: 1.2,
        end_time_s: 2.0,
        converge_tolerance: Some(1e-3),
        time_step_s: None,
    };

    fn validate(&self) -> Result<()> {
        let nu = self.kinematic_viscosity_m2_per_s;
        if !(nu.is_finite() && (1e-9..=10.0).contains(&nu)) {
            return Err(bad("the kinematic viscosity is 1e-9 to 10 m²/s"));
        }
        if !(self.density_kg_per_m3.is_finite() && (1e-3..=1e5).contains(&self.density_kg_per_m3)) {
            return Err(bad("the density is 0.001 to 100 000 kg/m³"));
        }
        if !(self.end_time_s.is_finite() && self.end_time_s > 0.0 && self.end_time_s <= 1e6) {
            return Err(bad("the end time is above 0 and at most 1e6 s"));
        }
        if self.converge_tolerance.is_some_and(|t| !(t.is_finite() && t > 0.0 && t < 0.5)) {
            return Err(bad("the convergence tolerance is above 0 and below 0.5"));
        }
        if self.time_step_s.is_some_and(|dt| !(dt.is_finite() && (1e-6..=10.0).contains(&dt) && dt <= self.end_time_s)) {
            return Err(bad("the time step is 1e-6 to 10 s, and at most the end time"));
        }
        Ok(())
    }
}

/// The goal a run that should stop once it settles watches when the study has none.
pub const SETTLE_GOAL: &str = "settle_mean_speed";

/// The air's speed an ionic-wind study's time step is fitted to when nothing in it is faster, m/s.
const ION_WIND_M_PER_S: f64 = 2.0;

/// Puts `flow` into the built `case`: viscosity, density, a stable time step, the steps that
/// reach the end time and, with a tolerance, the goals' early stop.
fn apply_flow(case: &mut Value, flow: &ModelFlow, speed_m_per_s: f64, notes: &mut Vec<String>) -> Result<()> {
    let nodes = case_scene::nodes(case)?;
    let smallest: Vec<f64> = nodes.iter().map(|axis| axis.windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min)).collect();
    if smallest.iter().any(|h| !(h.is_finite() && *h > 0.0)) {
        return Err(bad("the grid has no cells to fit a time step to"));
    }
    let inverse: f64 = smallest.iter().map(|h| 1.0 / h).sum();
    let inverse_sq: f64 = smallest.iter().map(|h| 1.0 / (h * h)).sum();
    let nu = flow.kinematic_viscosity_m2_per_s;
    let fastest = 2.0 * speed_m_per_s.max(0.05);
    let automatic = (0.4 / (fastest * inverse)).min(0.4 / (nu * inverse_sq)).min(flow.end_time_s);
    let dt = flow.time_step_s.map_or(automatic, |chosen| chosen.min(flow.end_time_s));
    if dt > 4.0 * automatic {
        notes.push(format!(
            "the time step {dt:.3e} s is {:.0} times the automatic {automatic:.2e} s: check the result against a shorter step",
            dt / automatic
        ));
    }
    let wanted = (flow.end_time_s / dt).ceil();
    // At most the step limit, and at most the work limit's steps for this many cells.
    let cells = nodes.iter().map(|axis| axis.len().saturating_sub(1) as u64).product::<u64>().max(1);
    let most = crate::MAX_STEPS.min(crate::MAX_WORK / cells).max(1);
    let steps = (wanted.min(most as f64) as u64).max(1);
    if wanted > most as f64 {
        notes.push(format!(
            "the run's step limit ({most} steps for {cells} cells) reaches {:.3} s of the {} s asked for at a {dt:.2e} s time step; use larger cells or a shorter end time",
            steps as f64 * dt,
            flow.end_time_s
        ));
    }
    // The start and the end only: a frame of a full grid is several MiB, and a run's results
    // must stay under the companion's output limit.
    let interval = steps;
    // Pressure and momentum solved to tolerances relative to their own size: with real fluids
    // in small cells the solvers' absolute floor would otherwise stop them solving at all.
    case["config"]["piso_neighbour_update"] = serde_json::json!(true);
    case["config"]["scaled_momentum"] = serde_json::json!(true);
    case["config"]["kinematic_viscosity"] = serde_json::json!(nu);
    case["config"]["density"] = serde_json::json!(flow.density_kg_per_m3);
    case["config"]["dt"] = serde_json::json!(dt);
    case["output"] = serde_json::json!({"steps": steps, "output_interval": interval});
    if let Some(object) = case.as_object_mut() {
        // Without a goal of its own, a run that should stop once it settles watches the fluid's
        // mean speed.
        if flow.converge_tolerance.is_some() && !object.contains_key("goals") {
            object.insert("goals".into(), serde_json::json!([{"name": SETTLE_GOAL, "kind": "global_mean_speed"}]));
        }
        match flow.converge_tolerance {
            Some(tolerance) if object.contains_key("goals") => {
                let window = (steps / 50).clamp(10, 500);
                object.insert(
                    "goal_control".into(),
                    serde_json::json!({"window_steps": window, "relative_tolerance": tolerance, "stop_when_converged": true, "min_steps": (steps / 10).max(2 * window)}),
                );
            }
            _ => {
                object.remove("goal_control");
            }
        }
    }
    Ok(())
}

fn text(value: &str, what: &str) -> Result<()> {
    if value.trim().is_empty() || value.len() > 200 || value.chars().any(char::is_control) {
        return Err(Error::Invalid(format!("{what} must be 1 to 200 characters without control characters")));
    }
    Ok(())
}

impl ModelLink {
    /// The link as one condition of a climate sets it: the air's temperature (the inflow, and
    /// the buoyancy's reference and expansion for air), the breeze and the dust.
    pub fn conditioned(&self) -> ModelLink {
        let mut link = self.clone();
        let Some((_, c)) = &self.condition else { return link };
        let air_k = c.ambient_c + 273.15;
        if let Some(heat) = link.heat.as_mut() {
            heat.inflow_temperature_k = air_k;
            if let Some(b) = heat.buoyancy.as_mut() {
                b.reference_temperature_k = None;
                b.expansion_per_k = 1.0 / air_k;
            }
        }
        if let (Some(s), Some(breeze)) = (link.surroundings.as_mut(), c.breeze_m_per_s) {
            s.breeze_m_per_s = breeze;
        }
        if let (Some(d), Some(dust)) = (link.dust.as_mut(), c.dust_mg_per_m3) {
            d.concentration_mg_per_m3 = dust;
        }
        link
    }

    /// Every face the link names, in one order: the conditions', the refinements', the goals',
    /// the heat sources', the thermal conditions' and the fan's. [`ModelInput::faces`] resolves them in this order.
    pub fn face_refs(&self) -> Vec<&FaceRef> {
        let openings = self.openings.iter().map(|o| &o.face);
        let refined = self.refinements.iter().filter_map(|r| match &r.target {
            RefineTarget::Face { face } => Some(face),
            RefineTarget::Body { .. } | RefineTarget::Region { .. } => None,
        });
        let heat = self.heat.iter().flat_map(|h| h.face_sources.iter().map(|f| &f.face).chain(h.face_conditions.iter().map(|f| &f.face)));
        let fan = self.fan.iter().map(|f| &f.face);
        openings.chain(refined).chain(self.goals.iter().filter_map(|g| g.face.as_ref())).chain(heat).chain(fan).collect()
    }

    /// Bounded structure only; whether the bodies and faces exist is decided when building.
    pub fn validate(&self) -> Result<()> {
        if self.bodies.len() > MAX_BODIES {
            return Err(Error::Limit(format!("a model study names at most {MAX_BODIES} bodies")));
        }
        for body in &self.bodies {
            text(body, "a body name")?;
        }
        if let Some(selection) = &self.selection {
            text(selection, "a selection name")?;
            if !self.bodies.is_empty() {
                return Err(Error::Invalid("a model study takes its bodies from a list or from a part selection, not both".into()));
            }
        }
        if let Some(acoustics) = &self.acoustics {
            acoustics.validate()?;
        }
        if let Some(optics) = &self.optics {
            optics.validate()?;
        }
        if let Some(antenna) = &self.antenna {
            antenna.validate()?;
        }
        if let Some(vibration) = &self.vibration {
            vibration.validate()?;
        }
        if !(self.margin_mm.is_finite() && (0.0..=1e6).contains(&self.margin_mm)) {
            return Err(Error::Invalid("the margin must be 0 to 1e6 mm".into()));
        }
        if let Some(flow) = &self.flow {
            flow.validate()?;
        }
        if self.internal_fans.len() > MAX_OPENINGS || self.rotating.len() > MAX_OPENINGS {
            return Err(Error::Limit(format!("a model study has at most {MAX_OPENINGS} internal fans and {MAX_OPENINGS} rotating regions")));
        }
        for fan in &self.internal_fans {
            text(&fan.body, "an internal fan's body")?;
            if let Some(rpm) = fan.rpm
                && !(rpm.is_finite() && rpm != 0.0 && rpm.abs() <= MAX_FAN_RPM)
            {
                return Err(Error::Invalid(format!("{}: a fan's speed is a non-zero number of rpm up to {MAX_FAN_RPM}", fan.name)));
            }
        }
        for region in &self.rotating {
            if region.bodies.is_empty() || region.bodies.len() > MAX_BODIES {
                return Err(Error::Invalid(format!("{}: a rotating region turns 1 to {MAX_BODIES} bodies", region.name)));
            }
            for body in &region.bodies {
                text(body, "a rotating body")?;
            }
            if let Some([inner, outer]) = region.radii_mm
                && !(inner.is_finite() && outer.is_finite() && inner >= 0.0 && inner < outer && outer <= 1e6)
            {
                return Err(Error::Invalid(format!("{}: a rotating ring needs radii with 0 ≤ inner < outer ≤ 1e6 mm", region.name)));
            }
        }
        if self.porous.len() > MAX_OPENINGS {
            return Err(Error::Limit(format!("a model study has at most {MAX_OPENINGS} porous bodies")));
        }
        let mut porous = std::collections::BTreeSet::new();
        for p in &self.porous {
            text(&p.body, "a porous body")?;
            if !porous.insert(p.body.as_str()) {
                return Err(Error::Invalid(format!("{} is porous twice", p.body)));
            }
            let fine = |v: f64| (0.0..1e15).contains(&v);
            if !(fine(p.viscous_resistance_per_m2) && fine(p.inertial_resistance_per_m))
                || p.viscous_resistance_per_m2 + p.inertial_resistance_per_m <= 0.0
            {
                return Err(Error::Invalid(format!("{}: resistances are 0 or more, finite, and not both 0", p.body)));
            }
            if p.power_w.is_some_and(|w| !(0.0..=1e7).contains(&w)) {
                return Err(Error::Invalid(format!("{}: a porous body's heat is 0 to 10 MW", p.body)));
            }
            if p.power_w.is_some() && self.heat.is_none() {
                return Err(Error::Invalid(format!("{}: a porous body's heat needs heat on", p.body)));
            }
        }
        if self.mesh_level.is_some_and(|level| !(1..=MAX_MESH_LEVEL).contains(&level)) {
            return Err(Error::Invalid(format!("the mesh level is 1 to {MAX_MESH_LEVEL}")));
        }
        if self.cell_mm.is_some_and(|cell| !(cell.is_finite() && cell > 0.0 && cell <= 1e6)) {
            return Err(Error::Invalid("the cell size must be positive and at most 1e6 mm".into()));
        }
        if let Some(surroundings) = &self.surroundings {
            surroundings.validate()?;
            if self.analysis != Analysis::External {
                return Err(Error::Invalid("surroundings are for a study of the air around the model (external)".into()));
            }
        }
        if let Some(dust) = &self.dust {
            dust.validate()?;
        }
        if let Some(ions) = &self.ion_wind {
            ions.validate()?;
            if self.gpu_refine.is_some() {
                return Err(Error::Invalid("ionic wind runs on the processor: turn the graphics card off for this study".into()));
            }
            if self.cut_cells {
                return Err(Error::Invalid("ionic wind does not work with cut cells yet; turn cut cells off".into()));
            }
        }
        if let Some(climate) = &self.climate {
            climate.validate()?;
        }
        if let Some((of, condition)) = &self.condition {
            text(of, "a climate's study")?;
            condition.validate()?;
        }
        if self.openings.len() > MAX_OPENINGS {
            return Err(Error::Limit(format!("a model study has at most {MAX_OPENINGS} face conditions")));
        }
        let mut names = std::collections::BTreeSet::new();
        for opening in &self.openings {
            text(&opening.name, "a condition name")?;
            text(&opening.face.body, "a body name")?;
            text(&opening.face.face, "a face name")?;
            if !names.insert(opening.name.as_str()) {
                return Err(Error::Invalid(format!("two face conditions are named {}", opening.name)));
            }
            match opening.role {
                OpeningRole::Inlet { speed_m_per_s } if !(speed_m_per_s.is_finite() && speed_m_per_s > 0.0 && speed_m_per_s < 1e3) => {
                    return Err(Error::Invalid("inlet speed must be positive and below 1000 m/s".into()));
                }
                OpeningRole::Outlet { pressure_m2_per_s2 } if !(pressure_m2_per_s2.is_finite() && pressure_m2_per_s2.abs() <= 1e6) => {
                    return Err(Error::Invalid("outlet pressure must be finite and at most 1e6".into()));
                }
                _ => {}
            }
        }
        if self.refinements.len() > MAX_REFINEMENTS {
            return Err(Error::Limit(format!("a model study has at most {MAX_REFINEMENTS} local refinements")));
        }
        let mut refined = std::collections::BTreeSet::new();
        for r in &self.refinements {
            text(&r.name, "a refinement name")?;
            if !refined.insert(r.name.as_str()) {
                return Err(Error::Invalid(format!("two refinements are named {}", r.name)));
            }
            if !(2..=case_scene::MAX_REFINEMENT).contains(&r.factor) {
                return Err(Error::Invalid(format!("{}: split cells by 2 to {}", r.name, case_scene::MAX_REFINEMENT)));
            }
            if !(r.margin_cells.is_finite() && (0.0..=64.0).contains(&r.margin_cells)) {
                return Err(Error::Invalid(format!("{}: the margin must be 0 to 64 cells", r.name)));
            }
            match &r.target {
                RefineTarget::Body { body } => text(body, "a body name")?,
                RefineTarget::Face { face } => {
                    text(&face.body, "a body name")?;
                    text(&face.face, "a face name")?;
                }
                RefineTarget::Region { low_mm, high_mm } => {
                    if !(0..3).all(|a| low_mm[a].is_finite() && high_mm[a].is_finite() && low_mm[a] < high_mm[a]) {
                        return Err(bad(format!("{}: the region needs a finite box with low below high", r.name)));
                    }
                }
            }
        }
        if self.goals.len() > MAX_GOALS {
            return Err(Error::Limit(format!("a model study has at most {MAX_GOALS} goals")));
        }
        let mut goals = std::collections::BTreeSet::new();
        for g in &self.goals {
            let identifier = g.name.len() <= 60
                && g.name.chars().next().is_some_and(|c| c.is_ascii_alphabetic())
                && g.name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
            if !identifier {
                return Err(Error::Invalid(format!("goal name {:?}: use letters, digits and underscores, starting with a letter", g.name)));
            }
            if !goals.insert(g.name.as_str()) {
                return Err(Error::Invalid(format!("two goals are named {}", g.name)));
            }
            let ok = match g.kind {
                ModelGoalKind::FaceVolumeFlow | ModelGoalKind::FaceMeanPressure => g.face.is_some(),
                ModelGoalKind::PointPressure => g.point_mm.is_some_and(|p| p.iter().all(|v| v.is_finite())),
                ModelGoalKind::Equation => g.expression.as_ref().is_some_and(|e| !e.trim().is_empty() && e.len() <= 200),
                ModelGoalKind::BodyMaxTemperature | ModelGoalKind::BodyMeanTemperature => {
                    g.body.as_ref().is_some_and(|b| text(b, "a body name").is_ok())
                }
                ModelGoalKind::PointTemperature => g.point_mm.is_some_and(|p| p.iter().all(|v| v.is_finite())),
                ModelGoalKind::GlobalMaxSpeed
                | ModelGoalKind::GlobalMeanSpeed
                | ModelGoalKind::GlobalMaxPressure
                | ModelGoalKind::GlobalMinPressure
                | ModelGoalKind::GlobalMeanPressure
                | ModelGoalKind::GlobalMaxFluidTemperature
                | ModelGoalKind::GlobalMeanFluidTemperature
                | ModelGoalKind::GlobalMaxSolidTemperature => true,
            };
            if g.kind.thermal() && self.heat.is_none() {
                return Err(Error::Invalid(format!("goal {}: temperature goals need heat transfer on", g.name)));
            }
            if !ok {
                return Err(Error::Invalid(format!(
                    "goal {}: a face goal needs a face, a body goal a body, a point goal a finite point, an equation its expression",
                    g.name
                )));
            }
        }
        if let Some(heat) = &self.heat {
            heat.validate()?;
        }
        if let Some(fan) = &self.fan {
            fan.validate()?;
            if self.cut_cells && self.gpu_refine.is_none() {
                return Err(bad("cut cells do not work with a fan yet; turn cut cells off, or run on the graphics card"));
            }
        }
        if self.gpu_refine.is_some_and(|refine| !(1..=MAX_GPU_REFINE).contains(&refine)) {
            return Err(bad(format!("the graphics card's lattice is 1 to {MAX_GPU_REFINE} times finer than the grid")));
        }
        if self.built_from.as_ref().is_some_and(|hash| hash.len() != 64 || !hash.bytes().all(|b| b.is_ascii_hexdigit())) {
            return Err(Error::Invalid("the model digest must be 64 hexadecimal digits".into()));
        }
        Ok(())
    }
}

/// A named face of the model as exact geometry resolved it now.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ResolvedFace {
    /// The condition's name.
    pub name: String,
    /// The exact plane of a planar face (outward unit normal, a point on it, mm); `None` for a
    /// curved face.
    pub plane: Option<([f64; 3], [f64; 3])>,
    /// The design body the face is on.
    pub body: String,
    /// Which of that body's triangles in [`ModelInput::obj`] lie on the face (by exact nearest
    /// face of each triangle's centroid), in the body's own triangle order.
    pub triangles: Vec<usize>,
}

/// The centroid of each triangle of body `body` in the solver's tessellation `obj`, in its
/// triangle order: the points whose exact nearest model face says which face each triangle
/// belongs to (the engine answers that with the B-rep, never with this mesh).
pub fn triangle_centroids(obj: &str, body: &str) -> Result<Vec<[f64; 3]>> {
    let objects = case_scene::parse_obj(obj)?;
    let object = objects.iter().find(|o| o.name == body).ok_or_else(|| bad(format!("{body} was not tessellated")))?;
    Ok(object
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| object.vertices[i]);
            [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0)
        })
        .collect())
}

/// What the engine reads from the design for one build.
#[derive(Clone, Debug)]
pub struct ModelInput {
    /// The bodies, as the OBJ export writes them (mm).
    pub obj: String,
    /// The bodies' exact bounding box (mm).
    pub bounds_mm: [[f64; 3]; 2],
    /// Their exact total volume (mm³), to tell how much of it the grid holds.
    pub volume_mm3: f64,
    /// Every face the link names, in the order of [`ModelLink::face_refs`].
    pub faces: Vec<ResolvedFace>,
    /// The exact boxes (mm) of the bodies the link makes porous, which are not in `obj`.
    pub porous_boxes: Vec<(String, [[f64; 3]; 2])>,
}

impl ModelInput {
    /// The digest of everything the case is built from: the link's settings, the bodies'
    /// triangles and the faces' exact planes. The stored `built_from` is left out.
    pub fn digest(&self, link: &ModelLink) -> Result<String> {
        let mut settings = link.clone();
        settings.built_from = None;
        let mut hasher = Sha256::new();
        hasher.update(serde_json::to_vec(&settings).map_err(|e| Error::Json(e.to_string()))?);
        hasher.update(self.obj.as_bytes());
        for face in &self.faces {
            hasher.update(face.name.as_bytes());
            if let Some((normal, point)) = face.plane {
                for v in normal.iter().chain(&point) {
                    hasher.update(v.to_bits().to_le_bytes());
                }
            }
        }
        for (name, [low, high]) in &self.porous_boxes {
            hasher.update(name.as_bytes());
            for v in low.iter().chain(high) {
                hasher.update(v.to_bits().to_le_bytes());
            }
        }
        Ok(format!("{:x}", hasher.finalize()))
    }
}

/// A case built from the model, and what the user should know about it.
#[derive(Clone, Debug, Serialize, JsonSchema)]
pub struct Built {
    pub case: Value,
    /// The input digest to store in [`ModelLink::built_from`].
    pub digest: String,
    /// The CAD point at the domain origin (mm).
    pub origin_mm: [f64; 3],
    /// Which domain face each condition landed on, in order.
    pub placed: Vec<(String, String)>,
    /// Fraction of the bodies' exact volume that the grid's solid cells hold.
    pub solid_fraction: f64,
    /// Separate fluid regions on the grid.
    pub fluid_regions: usize,
    pub notes: Vec<String>,
    /// Admission problems of the built case; empty when it would be accepted.
    pub issues: Vec<String>,
}

fn bad(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

/// The domain face a planar model face lies on: its normal along an axis, pointing out of the
/// domain, and its plane within half a cell of that domain face.
fn patch_of(plane: ([f64; 3], [f64; 3]), domain: [[f64; 3]; 2], cell_mm: [f64; 3]) -> Option<usize> {
    let (normal, point) = plane;
    let axis = (0..3).find(|&a| normal[a].abs() > 1.0 - 1e-9)?;
    let side = usize::from(normal[axis] > 0.0);
    let boundary = domain[side][axis];
    ((point[axis] - boundary).abs() <= 0.5 * cell_mm[axis]).then_some(2 * axis + side)
}

/// The sub-cells per cell the companion's cut cells measure on (`cut_cells::MAX_SUB` there).
const CUT_SUB: usize = 8;

/// The bodies' volume as the companion's cut cells hold it: sub-cell centres inside a body on the
/// lattice `CUT_SUB` times finer than the grid, times their volume (m³).
fn cut_solid_volume(case: &Value) -> Result<f64> {
    let nodes = case_scene::nodes(case)?;
    let fine: [Vec<f64>; 3] = std::array::from_fn(|axis| {
        nodes[axis].windows(2).flat_map(|w| (0..CUT_SUB).map(move |s| w[0] + (w[1] - w[0]) * (s as f64 + 0.5) / CUT_SUB as f64)).collect()
    });
    let width: [Vec<f64>; 3] =
        std::array::from_fn(|axis| nodes[axis].windows(2).flat_map(|w| std::iter::repeat_n((w[1] - w[0]) / CUT_SUB as f64, CUT_SUB)).collect());
    let mut solid = vec![false; fine[0].len() * fine[1].len() * fine[2].len()];
    for b in case.get("bodies").and_then(Value::as_array).into_iter().flatten() {
        let vertices: Vec<[f64; 3]> = serde_json::from_value(b["vertices"].clone()).unwrap_or_default();
        let triangles: Vec<[usize; 3]> = serde_json::from_value(b["triangles"].clone()).unwrap_or_default();
        for (s, i) in solid.iter_mut().zip(crate::fluid_volume::voxelize_body(&vertices, &triangles, &fine[0], &fine[1], &fine[2])) {
            *s |= i;
        }
    }
    let (nx, ny) = (fine[0].len(), fine[1].len());
    Ok(solid.iter().enumerate().filter(|(_, s)| **s).map(|(c, _)| width[0][c % nx] * width[1][(c / nx) % ny] * width[2][c / (nx * ny)]).sum())
}

/// For each domain face, whether fluid touches it in the thin layer the companion's cut cells
/// measure next to it (an eighth of a cell): sample points there, against every surface body.
fn wetted_layers(case: &Value) -> Result<[bool; 6]> {
    let nodes = case_scene::nodes(case)?;
    let fine = |axis: usize| -> Vec<f64> {
        nodes[axis].windows(2).flat_map(|w| (0..CUT_SUB).map(move |s| w[0] + (w[1] - w[0]) * (s as f64 + 0.5) / CUT_SUB as f64)).collect()
    };
    let bodies: Vec<(Vec<[f64; 3]>, Vec<[usize; 3]>)> = case
        .get("bodies")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .map(|b| {
            (serde_json::from_value(b["vertices"].clone()).unwrap_or_default(), serde_json::from_value(b["triangles"].clone()).unwrap_or_default())
        })
        .collect();
    let mut wetted = [false; 6];
    for (patch, wet) in wetted.iter_mut().enumerate() {
        let axis = patch / 2;
        let list = &nodes[axis];
        let width = if patch % 2 == 0 { list[1] - list[0] } else { list[list.len() - 1] - list[list.len() - 2] };
        let layer = if patch % 2 == 0 { list[0] + 0.5 * width / CUT_SUB as f64 } else { list[list.len() - 1] - 0.5 * width / CUT_SUB as f64 };
        let mut axes: [Vec<f64>; 3] = [fine(0), fine(1), fine(2)];
        axes[axis] = vec![layer];
        let mut solid = vec![false; axes[0].len() * axes[1].len() * axes[2].len()];
        for (vertices, triangles) in &bodies {
            let inside = crate::fluid_volume::voxelize_body(vertices, triangles, &axes[0], &axes[1], &axes[2]);
            for (s, i) in solid.iter_mut().zip(inside) {
                *s |= i;
            }
        }
        *wet = solid.iter().any(|s| !s);
    }
    Ok(wetted)
}

/// The box of a face's triangles in case coordinates (metres), from the body as the case holds it.
fn face_box(case: &Value, face: &ResolvedFace) -> Option<([f64; 3], [f64; 3])> {
    let name = case_scene::part_name(&face.body);
    let body = case.get("bodies")?.as_array()?.iter().find(|b| b["name"].as_str() == Some(name.as_str()))?;
    let vertices: Vec<[f64; 3]> = serde_json::from_value(body["vertices"].clone()).ok()?;
    let triangles: Vec<[usize; 3]> = serde_json::from_value(body["triangles"].clone()).ok()?;
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    for &t in &face.triangles {
        for &v in triangles.get(t)? {
            let p = vertices.get(v)?;
            for a in 0..3 {
                low[a] = low[a].min(p[a]);
                high[a] = high[a].max(p[a]);
            }
        }
    }
    low[0].is_finite().then_some((low, high))
}

/// A case identifier for a condition's patch on a body: its name made ASCII and unique.
fn patch_name(name: &str, taken: &mut std::collections::BTreeSet<String>) -> String {
    let mut base: String = name.trim().chars().map(|c| if c.is_ascii_alphanumeric() || c == '-' { c } else { '_' }).take(70).collect();
    if !base.as_bytes().first().is_some_and(u8::is_ascii_alphanumeric) {
        base.insert_str(0, "face_");
    }
    let mut candidate = base.clone();
    let mut n = 2;
    while taken.contains(&candidate) {
        candidate = format!("{base}_{n}");
        n += 1;
    }
    taken.insert(candidate.clone());
    candidate
}

/// Put `opening` on its own body's surface: a solver patch over the body's triangles on the
/// face (`body_face_conditions_v1`), with the condition's velocity and pressure. Returns the patch.
fn body_face_condition(
    case: &mut Value,
    opening: &Opening,
    face: &ResolvedFace,
    objects: &[case_scene::MeshObject],
    taken: &mut std::collections::BTreeSet<String>,
) -> Result<String> {
    if case.get("thermal").is_some_and(|t| !t.is_null()) && matches!(opening.role, OpeningRole::Inlet { .. } | OpeningRole::Outlet { .. }) {
        return Err(bad(format!(
            "{}: inlets and outlets on faces inside the domain do not work with heat transfer yet; put it on a face on the domain boundary",
            opening.name
        )));
    }
    let object = objects
        .iter()
        .find(|o| o.name == face.body)
        .ok_or_else(|| bad(format!("{}: the body {} is not in the model's tessellation", opening.name, face.body)))?;
    if face.triangles.is_empty() || face.triangles.iter().any(|t| *t >= object.triangles.len()) {
        return Err(bad(format!("{}: the face has no triangles in the model's tessellation", opening.name)));
    }
    // The face's outward normal, area-weighted over its triangles (exact for a flat face).
    let mut normal = [0.0; 3];
    for &t in &face.triangles {
        let [a, b, c] = object.triangles[t].map(|i| object.vertices[i]);
        let (u, v) = ([0, 1, 2].map(|k| b[k] - a[k]), [0, 1, 2].map(|k| c[k] - a[k]));
        let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
        for k in 0..3 {
            normal[k] += n[k];
        }
    }
    let length = normal.iter().map(|v| v * v).sum::<f64>().sqrt();
    if !(length.is_finite() && length > 0.0) {
        return Err(bad(format!("{}: the face's triangles enclose no area", opening.name)));
    }
    let normal = normal.map(|v| v / length);
    let patch = patch_name(&opening.name, taken);
    let push = |case: &mut Value, key: &str, row: Value| -> Result<()> {
        let object = case.as_object_mut().ok_or_else(|| bad("case must be an object"))?;
        object.entry(key).or_insert_with(|| serde_json::json!([])).as_array_mut().ok_or_else(|| bad(format!("{key} must be an array")))?.push(row);
        Ok(())
    };
    push(case, "face_conditions", serde_json::json!({"name": patch, "body": case_scene::part_name(&face.body), "triangles": face.triangles}))?;
    // The fluid is on the outward side of the body's face, so inflow runs along the normal.
    match opening.role {
        OpeningRole::Inlet { speed_m_per_s } => {
            let value = serde_json::json!({"x": normal[0] * speed_m_per_s, "y": normal[1] * speed_m_per_s, "z": normal[2] * speed_m_per_s});
            push(case, "velocity_boundaries", serde_json::json!({"patch": patch, "kind": "fixed_value", "value": value}))?;
            push(case, "pressure_boundaries", serde_json::json!({"patch": patch, "kind": "zero_gradient", "value": 0.0}))?;
        }
        OpeningRole::Outlet { pressure_m2_per_s2 } => {
            push(case, "velocity_boundaries", serde_json::json!({"patch": patch, "kind": "zero_gradient", "value": {"x": 0.0, "y": 0.0, "z": 0.0}}))?;
            push(case, "pressure_boundaries", serde_json::json!({"patch": patch, "kind": "fixed_value", "value": pressure_m2_per_s2}))?;
        }
        OpeningRole::Wall => {
            push(case, "velocity_boundaries", serde_json::json!({"patch": patch, "kind": "fixed_value", "value": {"x": 0.0, "y": 0.0, "z": 0.0}}))?;
        }
        OpeningRole::Symmetry => {
            push(case, "velocity_boundaries", serde_json::json!({"patch": patch, "kind": "slip", "value": {"x": 0.0, "y": 0.0, "z": 0.0}}))?;
        }
    }
    Ok(patch)
}

/// Put `fan` on the domain face its model face lies on, blowing against a domain face with a
/// fixed pressure (an outlet).
fn put_fan(
    case: &mut Value,
    fan: &ModelFan,
    face: &ResolvedFace,
    domain: [[f64; 3]; 2],
    cell_mm: [f64; 3],
    wetted: [bool; 6],
    given: &[Option<(String, OpeningRole)>; 6],
) -> Result<()> {
    let Some(side) = face.plane.and_then(|plane| patch_of(plane, domain, cell_mm)).filter(|p| wetted[*p]) else {
        return Err(bad(format!("{}: a fan goes on a flat face of the model on the domain boundary, such as a duct's open end", fan.name)));
    };
    if let Some((other, _)) = &given[side] {
        return Err(bad(format!("{} and {other} are on the same domain face ({}); a fan takes the whole face", fan.name, PATCHES[side])));
    }
    let patch = PATCHES[side];
    let reference = case
        .get("pressure_boundaries")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter(|row| row["kind"] == "fixed_value")
        .filter_map(|row| row["patch"].as_str())
        .find(|p| PATCHES.contains(p) && *p != patch)
        .map(str::to_string)
        .ok_or_else(|| bad(format!("{}: the fan needs an outlet on the domain boundary to blow against", fan.name)))?;
    if let Some(object) = case.as_object_mut() {
        // The fan owns its face's velocity and pressure.
        for key in ["velocity_boundaries", "pressure_boundaries"] {
            if let Some(rows) = object.get_mut(key).and_then(Value::as_array_mut) {
                rows.retain(|row| row["patch"].as_str() != Some(patch));
            }
        }
        let curve: Vec<Value> = fan.curve.iter().map(|[q, p]| serde_json::json!({"volume_flow_m3_per_s": q, "pressure_rise_pa": p})).collect();
        let middle = fan.curve.first().zip(fan.curve.last()).map_or(0.0, |(a, b)| 0.5 * (a[0] + b[0]));
        object.insert(
            "fan".into(),
            serde_json::json!({
                "patch": patch,
                "reference_patch": reference,
                "pressure_convention": if fan.total_pressure { "total" } else { "static" },
                "curve": curve,
                "initial_volume_flow_m3_per_s": middle,
            }),
        );
    }
    Ok(())
}

/// The case's thermal block for `heat`: the fluid, the inflow temperature and a solid for
/// every body of the case (its material, or the starter one with a note).
fn thermal_block(case: &Value, heat: &ModelHeat, notes: &mut Vec<String>) -> Result<Value> {
    let parts: Vec<String> = case
        .get("bodies")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .chain(case.get("obstacles").and_then(Value::as_array).into_iter().flatten())
        .filter_map(|b| b["name"].as_str().map(str::to_string))
        .collect();
    // A part the study leaves out keeps its material for when it is back: a live part selection
    // or a size limit takes parts in and out of a study as the design changes.
    let left_out: Vec<&str> = heat.materials.iter().filter(|m| !parts.contains(&case_scene::part_name(&m.body))).map(|m| m.body.as_str()).collect();
    if !left_out.is_empty() {
        notes.push(format!("{} have a material but the study leaves them out; it is kept for when they are back", left_out.join(", ")));
    }
    let lit = |part: &str| heat.light.as_ref().and_then(|l| l.absorbed_w.get(part)).copied().unwrap_or(0.0);
    if let Some(light) = &heat.light {
        let (inside, outside): (Vec<_>, Vec<_>) = light.absorbed_w.iter().filter(|(_, w)| **w > 0.0).partition(|(part, _)| parts.contains(part));
        notes.push(format!(
            "light of study {} warms {} bodies with {:.4} W in all",
            light.study,
            inside.len(),
            inside.iter().map(|(_, w)| **w).sum::<f64>()
        ));
        if !outside.is_empty() {
            let names: Vec<&str> = outside.iter().map(|(part, _)| part.as_str()).collect();
            notes.push(format!("light also falls on {}, which this study leaves out", names.join(", ")));
        }
    }
    let mut starter = Vec::new();
    let solids: Vec<Value> = parts
        .iter()
        .map(|part| match heat.materials.iter().find(|m| case_scene::part_name(&m.body) == *part) {
            Some(m) => {
                let mut row = serde_json::json!({
                    "obstacle": part,
                    "conductivity_w_per_m_k": vec![m.conductivity_w_per_m_k; 3],
                    "power_w": m.power_w + lit(part),
                });
                for (key, value) in [
                    ("density_kg_per_m3", m.density_kg_per_m3),
                    ("specific_heat_j_per_kg_k", m.specific_heat_j_per_kg_k),
                    ("max_temperature_k", m.max_temperature_k),
                ] {
                    if let Some(value) = value {
                        row[key] = serde_json::json!(value);
                    }
                }
                row
            }
            None => {
                starter.push(part.clone());
                serde_json::json!({"obstacle": part, "conductivity_w_per_m_k": vec![STARTER_CONDUCTIVITY; 3], "power_w": lit(part)})
            }
        })
        .collect();
    if !starter.is_empty() {
        notes.push(format!(
            "{} have no material and conduct like the starter material ({STARTER_CONDUCTIVITY} W/(m·K), no power); set their materials",
            starter.join(", ")
        ));
    }
    let mut block = serde_json::json!({
        "fluid": {"specific_heat_j_per_kg_k": heat.fluid.specific_heat_j_per_kg_k, "conductivity_w_per_m_k": heat.fluid.conductivity_w_per_m_k},
        "inflow_temperature_k": heat.inflow_temperature_k,
        "solids": solids,
        // Power, heat capacity and conductivity by what each cell holds (`partial_cells_v1`).
        "partial_cells": true,
    });
    if let Some(b) = &heat.buoyancy {
        block["buoyancy"] = serde_json::json!({
            "gravity_m_per_s2": b.gravity_m_per_s2,
            "expansion_per_k": b.expansion_per_k,
            "reference_temperature_k": b.reference_temperature_k.unwrap_or(heat.inflow_temperature_k),
        });
        let without: Vec<&str> = heat
            .materials
            .iter()
            .filter(|m| m.density_kg_per_m3.is_none() || m.specific_heat_j_per_kg_k.is_none())
            .map(|m| m.body.as_str())
            .collect();
        if !without.is_empty() {
            notes.push(format!(
                "with natural convection the heat runs in time with the flow: {} have no density or specific heat, so they warm up at a stand-in rate and only the settled temperatures mean anything",
                without.join(", ")
            ));
        }
    }
    Ok(block)
}

/// Heat sources on body faces (`face_heat_sources_v1`) and thermal conditions on the faces on
/// the domain boundary, into the case's thermal block.
fn heat_on_faces(
    case: &mut Value,
    heat: &ModelHeat,
    source_faces: &[ResolvedFace],
    thermal_faces: &[ResolvedFace],
    domain: [[f64; 3]; 2],
    cell_mm: [f64; 3],
) -> Result<()> {
    let mut sources = Vec::new();
    for (source, face) in heat.face_sources.iter().zip(source_faces) {
        if face.triangles.is_empty() {
            return Err(bad(format!("{}: the face has no triangles in the model's tessellation", source.name)));
        }
        sources.push(serde_json::json!({"name": source.name, "body": case_scene::part_name(&face.body), "triangles": face.triangles, "power_w": source.power_w}));
    }
    let mut boundaries: Vec<Value> = Vec::new();
    let mut given: [Option<&str>; 6] = Default::default();
    for (condition, face) in heat.face_conditions.iter().zip(thermal_faces) {
        // The energy equation covers solid and fluid cells alike, so a side of the domain that
        // only solid touches (a cold plate under the whole model) takes a condition too.
        let Some(side) = face.plane.and_then(|plane| patch_of(plane, domain, cell_mm)) else {
            return Err(bad(format!(
                "{}: a thermal condition goes on a flat face on the domain boundary; on a face inside the domain, give a heat source",
                condition.name
            )));
        };
        if let Some(other) = given[side] {
            return Err(bad(format!("{} and {other} are on the same domain face ({}); keep one", condition.name, PATCHES[side])));
        }
        given[side] = Some(&condition.name);
        let row = match condition.condition {
            ThermalFace::Adiabatic => serde_json::json!({"kind": "adiabatic"}),
            ThermalFace::Temperature { temperature_k } => serde_json::json!({"kind": "temperature", "temperature_k": temperature_k}),
            ThermalFace::HeatFlux { w_per_m2 } => serde_json::json!({"kind": "heat_flux", "w_per_m2": w_per_m2}),
            ThermalFace::Convection { h_w_per_m2_k, ambient_k } => {
                serde_json::json!({"kind": "convection", "h_w_per_m2_k": h_w_per_m2_k, "ambient_k": ambient_k})
            }
        };
        boundaries.push(serde_json::json!({"patch": PATCHES[side], "condition": row}));
    }
    if let Some(thermal) = case.get_mut("thermal").and_then(Value::as_object_mut) {
        if !sources.is_empty() {
            thermal.insert("face_sources".into(), Value::Array(sources));
        }
        if !boundaries.is_empty() {
            thermal.insert("boundaries".into(), Value::Array(boundaries));
        }
    }
    Ok(())
}

/// Build the solver case for `link` from `base` (the study's settings: fluid, time step,
/// thermal records) and the model as `input` describes it now.
pub fn build(base: &Value, link: &ModelLink, input: &ModelInput) -> Result<Built> {
    if crate::acoustics::is_acoustic(base) {
        return crate::acoustics::build(base, link, input);
    }
    if crate::optics::is_optical(base) {
        return crate::optics::build(base, link, input);
    }
    if crate::antenna::is_antenna(base) {
        return crate::antenna::build(base, link, input);
    }
    if crate::vibration::is_vibration(base) {
        return crate::vibration::build(base, link, input);
    }
    link.validate()?;
    // The digest is of the link as stored; the case is built from it with its condition applied.
    let stored = link;
    let conditioned = link.conditioned();
    let link = &conditioned;
    if base.get("solver").and_then(Value::as_str) != Some("collocated_flow3d") {
        return Err(bad("a model study needs a 3-D flow case (collocated_flow3d)"));
    }
    if input.faces.len() != link.face_refs().len() {
        return Err(bad("every face the study names needs its resolved face"));
    }
    let (opening_faces, rest) = input.faces.split_at(link.openings.len());
    let refine_count = link.refinements.iter().filter(|r| matches!(r.target, RefineTarget::Face { .. })).count();
    let (refine_faces, rest) = rest.split_at(refine_count);
    let goal_count = link.goals.iter().filter(|g| g.face.is_some()).count();
    let (goal_faces, rest) = rest.split_at(goal_count.min(rest.len()));
    let source_count = link.heat.as_ref().map_or(0, |h| h.face_sources.len());
    let (source_faces, rest) = rest.split_at(source_count.min(rest.len()));
    let thermal_count = link.heat.as_ref().map_or(0, |h| h.face_conditions.len());
    let (thermal_faces, fan_faces) = rest.split_at(thermal_count.min(rest.len()));
    let margin = match link.analysis {
        Analysis::Internal => 0.0,
        Analysis::External => link.margin_mm,
    };
    let [low, high] = input.bounds_mm;
    if (0..3).any(|a| !(low[a].is_finite() && high[a].is_finite() && high[a] > low[a])) {
        return Err(bad("the bodies have no extent along every axis; a flat body cannot bound a fluid domain"));
    }
    let domain = [low.map(|v| v - margin), high.map(|v| v + margin)];
    let options = ImportOptions {
        // Every body is its exact triangle surface, so a condition can name any of its faces.
        representation: Representation::Surface,
        fit_domain: true,
        margin_mm: margin,
        cell_mm: link.cell_mm,
        replace_parts: true,
        domain_mm: Some(domain),
        cell_scale: link.mesh_level.filter(|_| link.cell_mm.is_none()).map(cell_scale),
        ..Default::default()
    };
    // Conditions on body faces belong to the last build: drop them and their patches' rows,
    // so a removed condition leaves nothing behind. The domain faces' rows stay.
    let mut base = base.clone();
    if let Some(object) = base.as_object_mut() {
        object.remove("face_conditions");
        // Goals, heat transfer and the fan of a study of the model are the link's.
        object.remove("goals");
        object.remove("thermal");
        object.remove("fan");
        object.remove("porous_blocks");
        object.remove("internal_fans");
        object.remove("rotating_regions");
        object.remove("dust");
        object.remove("ion_wind");
        for key in ["velocity_boundaries", "pressure_boundaries"] {
            if let Some(rows) = object.get_mut(key).and_then(Value::as_array_mut) {
                rows.retain(|row| row["patch"].as_str().is_some_and(|patch| PATCHES.contains(&patch)));
            }
        }
    }
    // Local refinements on the imported grid.
    let refine = |imported: &case_scene::Imported| -> Result<Value> {
        let mut case = imported.edit.case.clone();
        let mut refine_face = refine_faces.iter();
        for r in &link.refinements {
            let edit = match &r.target {
                RefineTarget::Body { body } => case_scene::refine_around(&case, &[case_scene::part_name(body)], r.factor, r.margin_cells),
                RefineTarget::Region { low_mm, high_mm } => {
                    let (dimensions, lengths) = case_scene::grid(&case)?;
                    let pad = [0, 1, 2].map(|a| r.margin_cells * lengths[a] / dimensions[a] as f64);
                    let origin = imported.origin_mm;
                    // A box edge on a grid node (an adaptive box is whole cells) must not reach
                    // into the next cell through rounding: a nanometre inside.
                    const INSIDE_M: f64 = 1e-9;
                    case_scene::refine_region(
                        &case,
                        [0, 1, 2].map(|a| (low_mm[a] - origin[a]) / 1000.0 - pad[a] + INSIDE_M),
                        [0, 1, 2].map(|a| (high_mm[a] - origin[a]) / 1000.0 + pad[a] - INSIDE_M),
                        r.factor,
                    )
                }
                RefineTarget::Face { .. } => {
                    let face = refine_face.next().ok_or_else(|| bad("a refinement's face is missing"))?;
                    let (low, high) =
                        face_box(&case, face).ok_or_else(|| bad(format!("{}: the face has no triangles in the model's tessellation", r.name)))?;
                    let (dimensions, lengths) = case_scene::grid(&case)?;
                    let pad = [0, 1, 2].map(|a| r.margin_cells * lengths[a] / dimensions[a] as f64);
                    // A flat face has no thickness along its normal: give the box a sliver there
                    // so the cells on both sides of it count, and only there.
                    let sliver = [0, 1, 2].map(|a| if high[a] - low[a] <= 1e-9 * lengths[a] { 1e-9 * lengths[a] } else { 0.0 });
                    case_scene::refine_region(
                        &case,
                        [0, 1, 2].map(|a| low[a] - pad[a] - sliver[a]),
                        [0, 1, 2].map(|a| high[a] + pad[a] + sliver[a]),
                        r.factor,
                    )
                }
            }
            .map_err(|e| match e {
                // Kept apart: an automatic grid makes room for it below.
                Error::Limit(m) => Error::Limit(format!("{}: {m}", r.name)),
                e => bad(format!("{}: {e}", r.name)),
            })?;
            case = edit.case;
        }
        Ok(case)
    };
    // An automatic grid is the finest that fits: when the refinements would take it past the
    // cell limit, its base cells grow (15 % a time, to at most 8 times the size) until they fit.
    // A typed cell size is the user's: the refinement is refused instead.
    let automatic = link.cell_mm.is_none();
    let mut grow = 1.0f64;
    let (imported, mut case) = loop {
        let mut options = options.clone();
        if automatic {
            options.cell_scale = Some(options.cell_scale.unwrap_or(1.0) * grow);
        }
        let imported = case_scene::import_components(&base, &input.obj, &options)?;
        match refine(&imported) {
            Ok(case) => break (imported, case),
            Err(Error::Limit(_)) if automatic && grow * 1.15 <= 8.0 => grow *= 1.15,
            Err(e) => return Err(e),
        }
    };
    let mut notes = imported.notes.clone();
    if grow > 1.0 {
        notes.push(format!(
            "the local refinements needed room under the cell limit: the automatic cells are {grow:.2} times the size the bodies ask for"
        ));
    }
    if !link.refinements.is_empty() {
        case_scene::fit_time_step(&mut case, &mut notes);
    }
    if let Some(heat) = &link.heat {
        let thermal = thermal_block(&case, heat, &mut notes)?;
        if let Some(object) = case.as_object_mut() {
            object.insert("thermal".into(), thermal);
        }
    }
    // Ionic wind: the emitters are wires with no cell of their own (lumped); every electrode
    // must be a body of the study.
    if let Some(ions) = &link.ion_wind {
        let names: Vec<String> =
            case.get("bodies").and_then(Value::as_array).into_iter().flatten().filter_map(|b| b["name"].as_str().map(str::to_owned)).collect();
        for body in ions.bodies() {
            if !names.contains(&case_scene::part_name(body)) {
                return Err(bad(format!("{body} is an electrode of the ionic wind but not a body of the study")));
            }
        }
        if let Some(bodies) = case.get_mut("bodies").and_then(Value::as_array_mut) {
            for body in bodies {
                if ions.emitters.iter().any(|e| body["name"].as_str() == Some(case_scene::part_name(&e.body).as_str())) {
                    body["lumped"] = Value::Bool(true);
                }
            }
        }
        if let Some(object) = case.as_object_mut() {
            object.insert("ion_wind".into(), ions.case_block());
        }
    }
    let grid_nodes = case_scene::nodes(&case)?;
    let cell_mm = [0, 1, 2].map(|a| grid_nodes[a].windows(2).map(|w| w[1] - w[0]).fold(f64::INFINITY, f64::min) * 1000.0);
    if link.cut_cells {
        // On the graphics card the cut cells are the lattice's own, and what is solved on the
        // grid keeps its whole cells: only what turns does not go with them there.
        let on_card = link.gpu_refine.is_some();
        for (key, what) in [
            ("thermal", "heat transfer"),
            ("transferred", "transferred boundary conditions"),
            ("rotating_regions", "rotating regions"),
            ("internal_fans", "internal fans"),
            ("porous_blocks", "porous blocks"),
            ("fan", "an external fan"),
        ] {
            if on_card && key != "rotating_regions" {
                continue;
            }
            if case.get(key).is_some_and(|v| !v.is_null() && v.as_array().is_none_or(|rows| !rows.is_empty())) {
                return Err(bad(format!("cut cells do not work with {what} yet; turn cut cells off")));
            }
        }
        if let Some(object) = case.as_object_mut() {
            object.insert("cut_cells".into(), Value::Bool(true));
        }
    } else if let Some(object) = case.as_object_mut() {
        object.remove("cut_cells");
    }
    // A domain face that the bodies cover entirely has no fluid next to it: it takes no
    // condition at all (the solver refuses one there). With cut cells the solver looks at the
    // thin layer next to the face, so this does too.
    let wetted = if link.cut_cells {
        wetted_layers(&case)?
    } else {
        let volume = crate::fluid_volume::fluid_volume(&case)?;
        // A part the grid holds no cell centre of is lumped: the grid faces it crosses are its
        // walls in the flow (a plate thinner than a cell), and with heat its power goes into the
        // cells its volume lies in and its temperature is read there (partial cells).
        if !volume.empty_bodies.is_empty() {
            if let Some(bodies) = case.get_mut("bodies").and_then(Value::as_array_mut) {
                for body in bodies {
                    if body["name"].as_str().is_some_and(|name| volume.empty_bodies.iter().any(|e| e == name)) {
                        body["lumped"] = Value::Bool(true);
                    }
                }
            }
            notes.push(format!(
                "{} take no grid cell and are lumped: the grid faces they cross are their walls{}",
                volume.empty_bodies.join(", "),
                if link.heat.is_some() { ", their power goes into the cells they lie in, and their temperature is read there" } else { "" }
            ));
        }
        volume.wetted
    };
    for (patch, name) in PATCHES.iter().enumerate() {
        if wetted[patch] {
            continue;
        }
        if let Some(object) = case.as_object_mut() {
            for key in ["velocity_boundaries", "pressure_boundaries"] {
                if let Some(rows) = object.get_mut(key).and_then(Value::as_array_mut) {
                    rows.retain(|row| row["patch"].as_str() != Some(name));
                }
            }
        }
    }
    if link.analysis == Analysis::Internal {
        // Inside an enclosure every domain face with fluid at it is a wall unless a condition
        // opens it.
        for (patch, name) in PATCHES.iter().enumerate() {
            if wetted[patch] && case.pointer("/fan/patch").and_then(Value::as_str) != Some(*name) {
                case = case_scene::set_patch_role(&case, patch, RoleInput::Wall)?.case;
            }
        }
    }
    if let Some(surroundings) = &link.surroundings {
        // The air around the model; conditions on faces of the model come after and win.
        for (patch, role) in surroundings.roles().into_iter().enumerate() {
            if wetted[patch] && case.pointer("/fan/patch").and_then(Value::as_str) != Some(PATCHES[patch]) {
                case = case_scene::set_patch_role(&case, patch, role)?.case;
            }
        }
        if let Some(object) = case.as_object_mut() {
            let [x, y, z] = surroundings.initial_velocity();
            object.insert("initial_velocity".into(), serde_json::json!({"x": x, "y": y, "z": z}));
        }
    }
    if link.close_thin_walls
        && let Some(bodies) = case.get_mut("bodies").and_then(Value::as_array_mut)
    {
        for body in bodies {
            body["lumped"] = Value::Bool(true);
        }
        notes.push(
            "thin walls are closed: every grid face a body's surface crosses between two fluid cells is its wall, and air they seal off is filled"
                .into(),
        );
    }
    let mut placed: Vec<(String, String)> = Vec::new();
    let mut given: [Option<(String, OpeningRole)>; 6] = Default::default();
    let objects = case_scene::parse_obj(&input.obj)?;
    let mut taken: std::collections::BTreeSet<String> = PATCHES.iter().map(|p| (*p).to_string()).collect();
    taken.extend(objects.iter().map(|o| case_scene::part_name(&o.name)));
    for (opening, face) in link.openings.iter().zip(opening_faces) {
        // A flat face on the domain boundary opens that domain face; any other face becomes a
        // patch on its own body.
        let Some(patch) = face.plane.and_then(|plane| patch_of(plane, domain, cell_mm)).filter(|p| wetted[*p]) else {
            let patch = body_face_condition(&mut case, opening, face, &objects, &mut taken)?;
            placed.push((opening.name.clone(), patch));
            continue;
        };
        if let Some((other, role)) = &given[patch]
            && *role != opening.role
        {
            return Err(bad(format!(
                "{} and {other} lie on the same domain face ({}) with different conditions; give them the same condition",
                opening.name, PATCHES[patch]
            )));
        }
        given[patch] = Some((opening.name.clone(), opening.role));
        case = case_scene::set_patch_role(&case, patch, opening.role.role())?.case;
        placed.push((opening.name.clone(), PATCHES[patch].to_string()));
    }
    if let Some(heat) = &link.heat {
        heat_on_faces(&mut case, heat, source_faces, thermal_faces, domain, cell_mm)?;
    }
    if let (Some(fan), Some(face)) = (&link.fan, fan_faces.first()) {
        put_fan(&mut case, fan, face, domain, cell_mm, wetted, &given)?;
    }
    // Goals: a face goal reads the patch the face is on, or a wall patch made for it.
    let mut goal_face = goal_faces.iter();
    let mut goals = Vec::new();
    for goal in &link.goals {
        let row = match goal.kind {
            ModelGoalKind::FaceVolumeFlow | ModelGoalKind::FaceMeanPressure => {
                let face = goal_face.next().ok_or_else(|| bad("a goal's face is missing"))?;
                let wanted = goal.face.as_ref();
                let patch = match link.openings.iter().position(|o| Some(&o.face) == wanted) {
                    Some(i) => placed[i].1.clone(),
                    None => match face.plane.and_then(|plane| patch_of(plane, domain, cell_mm)).filter(|p| wetted[*p]) {
                        Some(side) => PATCHES[side].to_string(),
                        None => {
                            let wall = Opening {
                                name: format!("goal_{}", goal.name),
                                face: wanted.cloned().ok_or_else(|| bad("a face goal needs its face"))?,
                                role: OpeningRole::Wall,
                            };
                            body_face_condition(&mut case, &wall, face, &objects, &mut taken)?
                        }
                    },
                };
                let kind = if goal.kind == ModelGoalKind::FaceVolumeFlow { "patch_volume_flow" } else { "patch_mean_pressure" };
                serde_json::json!({"name": goal.name, "kind": kind, "target": patch})
            }
            ModelGoalKind::PointPressure => {
                let p = goal.point_mm.unwrap_or_default();
                let at = [0, 1, 2].map(|a| (p[a] - imported.origin_mm[a]) / 1000.0);
                serde_json::json!({"name": goal.name, "kind": "point_pressure", "point": at})
            }
            ModelGoalKind::Equation => serde_json::json!({"name": goal.name, "kind": "equation", "expression": goal.expression}),
            ModelGoalKind::BodyMaxTemperature | ModelGoalKind::BodyMeanTemperature => {
                let body = goal.body.as_deref().unwrap_or_default();
                let part = case_scene::part_name(body);
                if !objects.iter().any(|o| o.name == body) {
                    return Err(bad(format!("goal {}: {body} is not a body of the study", goal.name)));
                }
                let kind = if goal.kind == ModelGoalKind::BodyMaxTemperature { "solid_max_temperature" } else { "solid_mean_temperature" };
                serde_json::json!({"name": goal.name, "kind": kind, "target": part})
            }
            ModelGoalKind::PointTemperature => {
                let p = goal.point_mm.unwrap_or_default();
                let at = [0, 1, 2].map(|a| (p[a] - imported.origin_mm[a]) / 1000.0);
                serde_json::json!({"name": goal.name, "kind": "point_temperature", "point": at})
            }
            // The global kinds have the companion's names.
            global => serde_json::json!({"name": goal.name, "kind": global}),
        };
        goals.push(row);
    }
    if !goals.is_empty()
        && let Some(object) = case.as_object_mut()
    {
        object.insert("goals".into(), Value::Array(goals));
    }
    if let Some(dust) = &link.dust {
        let gravity = link.heat.as_ref().and_then(|h| h.buoyancy).map_or([0.0, 0.0, -9.81], |b| b.gravity_m_per_s2);
        let air_k = link.heat.as_ref().map_or(293.15, |h| h.inflow_temperature_k);
        if let Some(object) = case.as_object_mut() {
            object.insert("dust".into(), dust.case_block(imported.origin_mm, gravity, air_k));
        }
    }
    // Fans inside the domain, on the cells their bodies cover.
    for fan in &link.internal_fans {
        let curve: Vec<(f64, f64)> = fan.curve.iter().map(|p| (p[0], p[1])).collect();
        case = case_scene::add_internal_fan(&case, &fan.name, &[case_scene::part_name(&fan.body)], &fan.direction, &curve)
            .map_err(|e| bad(format!("internal fan {}: {e}", fan.name)))?
            .case;
        if let Some(rpm) = fan.rpm
            && let Some(row) = case
                .get_mut("internal_fans")
                .and_then(Value::as_array_mut)
                .and_then(|rows| rows.iter_mut().find(|row| row["name"].as_str() == Some(fan.name.as_str())))
        {
            row["rpm"] = serde_json::json!(rpm);
        }
    }
    // Porous bodies: the cells whose centres lie in each one's exact box.
    if !input.porous_boxes.is_empty() {
        let nodes = case_scene::nodes(&case)?;
        let mut blocks = Vec::new();
        for p in &link.porous {
            let [low, high] = input
                .porous_boxes
                .iter()
                .find(|(name, _)| *name == p.body)
                .map(|(_, b)| *b)
                .ok_or_else(|| bad(format!("{} is porous but not in the study", p.body)))?;
            let mut range = [[0usize; 2]; 3];
            for (axis, slot) in range.iter_mut().enumerate() {
                let lo = (low[axis] - imported.origin_mm[axis]) / 1000.0;
                let hi = (high[axis] - imported.origin_mm[axis]) / 1000.0;
                let inside: Vec<usize> =
                    nodes[axis].windows(2).enumerate().filter(|(_, w)| (lo..=hi).contains(&(0.5 * (w[0] + w[1])))).map(|(i, _)| i).collect();
                let (Some(first), Some(last)) = (inside.first(), inside.last()) else {
                    return Err(bad(format!("{} is thinner than a cell along {}; set a smaller cell size", p.body, ["x", "y", "z"][axis])));
                };
                *slot = [*first, last + 1];
            }
            let mut block = serde_json::json!({
                "name": format!("porous_{}", case_scene::part_name(&p.body)),
                "min": [range[0][0], range[1][0], range[2][0]],
                "max": [range[0][1], range[1][1], range[2][1]],
                "viscous_resistance_per_m2": p.viscous_resistance_per_m2,
                "inertial_resistance_per_m": p.inertial_resistance_per_m,
            });
            if let (Some(power), Some(object)) = (p.power_w, block.as_object_mut()) {
                object.insert("power_w".into(), power.into());
            }
            blocks.push(block);
        }
        if let Some(object) = case.as_object_mut() {
            object.insert("porous_blocks".into(), Value::Array(blocks));
        }
        notes.push("porous bodies take the cells inside their boxes: a body that is not a box is taken as its box".into());
    }
    if let Some(flow) = &link.flow {
        // A fan blows at most its curve's largest flow; through the domain's narrowest side that
        // is the fastest it can drive the fluid on average.
        let fan_speed = link.fan.as_ref().map(|f| f.curve.as_slice()).into_iter().chain(link.internal_fans.iter().map(|f| f.curve.as_slice())).fold(
            0.0,
            |most: f64, curve| {
                let flow = curve.iter().map(|p| p[0].abs()).fold(0.0, f64::max);
                let size: Vec<f64> = (0..3).map(|a| (input.bounds_mm[1][a] - input.bounds_mm[0][a] + 2.0 * margin) / 1000.0).collect();
                let narrowest = (size[0] * size[1]).min(size[1] * size[2]).min(size[0] * size[2]);
                most.max(if narrowest > 0.0 { flow / narrowest } else { 1.0 })
            },
        );
        // Natural convection moves the fluid at about √(g·β·ΔT·H) over the domain's height H;
        // with a rise of 50 K that is an upper bound for most electronics and rooms.
        let buoyant_speed = link.heat.as_ref().and_then(|h| h.buoyancy).map_or(0.0, |b| {
            let g = b.gravity_m_per_s2.iter().map(|v| v * v).sum::<f64>().sqrt();
            let height = (0..3).map(|a| (input.bounds_mm[1][a] - input.bounds_mm[0][a] + 2.0 * margin) / 1000.0).fold(0.0, f64::max);
            (g * b.expansion_per_k * 50.0 * height).sqrt()
        });
        let speed = link
            .openings
            .iter()
            .filter_map(|o| match o.role {
                OpeningRole::Inlet { speed_m_per_s } => Some(speed_m_per_s.abs()),
                _ => None,
            })
            .fold(fan_speed.max(buoyant_speed), f64::max);
        // The ions of a corona blow the air at a few m/s, with no opening that says so.
        let speed = if link.ion_wind.is_some() { speed.max(ION_WIND_M_PER_S) } else { speed };
        // The template's time step no longer counts: say only what this one does.
        notes.retain(|n| !n.starts_with("the time step was cut"));
        apply_flow(&mut case, flow, speed, &mut notes)?;
    }
    // A climate condition's study: the climate's time step and air time, and the results alone
    // (no field files), so a run stays within what a design keeps and sixteen of them add up.
    if let (Some(_), Some(climate)) = (&link.condition, &link.climate) {
        let cells = case_scene::nodes(&case)?.iter().map(|axis| axis.len().saturating_sub(1) as u64).product::<u64>().max(1);
        let most = crate::MAX_STEPS.min(crate::MAX_WORK / cells).max(1);
        let wanted = (climate.air_time_s / climate.time_step_s).ceil() as u64;
        let steps = wanted.clamp(1, most);
        if wanted > most {
            notes.push(format!(
                "the run's step limit ({most} steps for {cells} cells) reaches {:.1} s of the {} s of air the climate asks for",
                steps as f64 * climate.time_step_s,
                climate.air_time_s
            ));
        }
        case["config"]["dt"] = serde_json::json!(climate.time_step_s);
        case["output"] = serde_json::json!({"steps": steps, "output_interval": steps});
        if let Some(control) = case.get_mut("goal_control").and_then(Value::as_object_mut) {
            let window = (steps / 8).clamp(10, 500);
            control.insert("window_steps".into(), serde_json::json!(window));
            control.insert("min_steps".into(), serde_json::json!((2 * window).max(steps / 4)));
        }
        if let Some(object) = case.as_object_mut() {
            object.insert("results_only".into(), Value::Bool(true));
        }
    }
    // Rotating regions around their bodies, after the time step is set: a region shortens it to
    // turn at most a tenth of a radian a step, with the run's steps to match.
    for region in &link.rotating {
        let parts: Vec<String> = region.bodies.iter().map(|b| case_scene::part_name(b)).collect();
        let radii = region.radii_mm.map(|r| r.map(|mm| mm / 1000.0));
        case = case_scene::add_rotating_ring(&case, &region.name, &parts, usize::from(region.axis), region.rpm, region.margin_cells, radii)
            .map_err(|e| bad(format!("rotating region {}: {e}", region.name)))?
            .case;
    }
    if !link.rotating.is_empty() {
        // The shorter step takes more steps: at most the run's step and work limits.
        let cells = case_scene::nodes(&case)?.iter().map(|axis| axis.len().saturating_sub(1) as u64).product::<u64>().max(1);
        let most = crate::MAX_STEPS.min(crate::MAX_WORK / cells).max(1);
        let steps = case["output"]["steps"].as_u64().unwrap_or(most);
        if steps > most {
            let dt = case["config"]["dt"].as_f64().unwrap_or(0.0);
            notes.push(format!(
                "turning at most 0.1 rad a step, the run's step limit ({most} steps) reaches {:.3} s; use larger cells or a shorter end time",
                most as f64 * dt
            ));
            case["output"] = serde_json::json!({"steps": most, "output_interval": most});
        }
    }
    // Inside an enclosure, air that no opening on the domain's sides reaches (the air in a bore
    // through a housing, say) is outside the device: name the open sides so the solver fills it.
    // Not when a condition sits on a body face inside the domain: air may enter there.
    let roles = case_scene::patch_roles(&case);
    let open_sides: Vec<&str> = (0..6)
        .filter(|p| matches!(roles[*p], case_scene::PatchRole::Inlet | case_scene::PatchRole::Outlet | case_scene::PatchRole::Fan))
        .map(|p| PATCHES[p])
        .collect();
    let on_sides = placed.iter().all(|(_, patch)| PATCHES.contains(&patch.as_str()));
    // On the graphics card cut cells are the lattice's own: heat, goals and dust keep the grid's
    // whole cells, so the air is filled there as without cut cells.
    let close_air = link.analysis == Analysis::Internal && (!link.cut_cells || link.gpu_refine.is_some()) && on_sides && !open_sides.is_empty();
    // The starting state is no result, and near the cell limit a frame is 7 MB of the run's
    // 16 MiB: keep only the end.
    if let Some(object) = case.as_object_mut() {
        object.insert("skip_initial_frame".into(), Value::Bool(true));
    }
    if let Some(mesh) = case.get_mut("mesh").and_then(Value::as_object_mut) {
        mesh.remove("open_sides");
        if close_air {
            mesh.insert("open_sides".into(), serde_json::json!(open_sides));
        }
    }
    // How much of the model the grid keeps, and where the fluid is.
    let volume = crate::fluid_volume::fluid_volume(&case)?;
    let closed_off: usize = volume.sealed().map(|r| r.cells).sum();
    if close_air && closed_off > 0 {
        notes.push(format!(
            "{closed_off} cells of air no opening reaches (outside the device, or closed in) are filled with the solid around them, not solved"
        ));
    }
    // What the solver will hold: whole cells for the staircase, the cut-cell sub-lattice with cut cells.
    let solid_m3 = if link.cut_cells { cut_solid_volume(&case)? } else { volume.solid_volume_m3 };
    let solid_fraction = if input.volume_mm3 > 0.0 { solid_m3 * 1e9 / input.volume_mm3 } else { 0.0 };
    if !link.cut_cells && (solid_fraction < 0.8 || solid_fraction > 1.25) {
        notes.push(format!(
            "the grid's solid cells hold {:.0} % of the bodies' volume, so walls thinner than a cell are lost or thickened; set a smaller cell size",
            solid_fraction * 100.0
        ));
    }
    if volume.fluid_cells == 0 {
        notes.push("no fluid cell is left: the bodies fill the domain".into());
    }
    if link.analysis == Analysis::Internal && placed.is_empty() {
        notes.push("no face has a condition, so the fluid is sealed in; give an inlet and an outlet".into());
    }
    if link.rotating.iter().any(|r| r.turning) {
        turn_parts(&mut case, link, volume.fluid_cells, &mut notes)?;
    } else if let Some(object) = case.as_object_mut() {
        // A case built from one whose parts moved keeps no frames of that.
        object.remove("motion_frames");
    }
    match link.gpu_refine {
        Some(refine) => gpu_flow(&mut case, refine, &mut notes)?,
        // Back on the processor: a case built from one for the card no longer asks for it.
        None => {
            if let Some(object) = case.as_object_mut() {
                object.remove("gpu");
            }
        }
    }
    let issues = crate::validate_case(&case).err().map(|e| vec![e.to_string()]).unwrap_or_default();
    Ok(Built {
        digest: input.digest(stored)?,
        case,
        origin_mm: imported.origin_mm,
        placed,
        solid_fraction,
        // The air filled is no region of the flow.
        fluid_regions: volume.regions.len() + volume.unlisted_regions - if close_air { volume.sealed().count() } else { 0 },
        notes,
        issues,
    })
}

/// The most cells the card's lattice may have (as the solver allows).
const MOST_LATTICE_CELLS: f64 = 1_073_741_824.0;

/// Makes the flow run on a graphics card (`gpu`), on a lattice `refine` times finer than the
/// grid's smallest cell, with the study's heat, goals, dust and moving parts, and without what
/// the card's solver does not do.
fn gpu_flow(case: &mut Value, refine: u8, notes: &mut Vec<String>) -> Result<()> {
    // The card lays one lattice of cubes over the grid, as fine everywhere as the smallest cell
    // asks: with local refinements that is many more cells than the grid has.
    let nodes = case_scene::nodes(case)?;
    let smallest = nodes.iter().flat_map(|axis| axis.windows(2).map(|w| w[1] - w[0])).fold(f64::INFINITY, f64::min);
    let uneven = case.pointer("/mesh/coordinates").is_some_and(|c| !c.is_null());
    if uneven && smallest.is_finite() && smallest > 0.0 {
        let lattice: f64 = nodes
            .iter()
            .map(|axis| match (axis.first(), axis.last()) {
                (Some(low), Some(high)) => ((high - low) * f64::from(refine) / smallest).round().max(1.0),
                _ => 1.0,
            })
            .product();
        if lattice > MOST_LATTICE_CELLS {
            return Err(bad(format!(
                "the graphics card's lattice is as fine everywhere as the smallest cell and would have {lattice:.0} cells: use a coarser local refinement or a lower lattice refinement, or run on the processor"
            )));
        }
        notes.push(format!(
            "the lattice is as fine everywhere as the grid's smallest cell ({:.3} mm cubes, {:.1} million cells)",
            smallest / f64::from(refine) * 1e3,
            lattice / 1e6
        ));
    }
    // Cut cells and openings on body faces do not go together on the card.
    let faces = case.get("face_conditions").and_then(Value::as_array).is_some_and(|rows| !rows.is_empty());
    if faces && case.get("cut_cells").and_then(Value::as_bool) == Some(true) {
        return Err(bad(
            "the graphics card does not do conditions on faces of bodies with cut cells yet; leave cut cells out, or run on the processor",
        ));
    }
    let object = case.as_object_mut().ok_or_else(|| bad("the case must be an object"))?;
    object.remove("turbulence");
    object.insert("gpu".into(), json!({"refine": refine}));
    notes.push(format!("the flow runs on the graphics card, on a lattice {refine} times finer than the grid along each axis"));
    Ok(())
}

/// How far the parts may turn in a step at the region's outer edge, in cells: a part's staircase
/// then steps at most a cell at a time.
const TURNING_CELLS_PER_STEP: f64 = 0.5;
/// The most playback frames a run keeps.
const MOST_TURNING_FRAMES: u64 = 48;
/// The bytes a fluid cell takes in the run's last field file (grid and fields, as text), and
/// one step in its diagnostics: what the run keeps besides the playback frames.
const FIELD_BYTES_PER_CELL: usize = 450;
const DIAGNOSTIC_BYTES_PER_STEP: usize = 1_400;

/// Makes the regions that turn their parts move them through the grid: the flow alone (heat
/// needs the frame), with an LES turbulence model and second-order convection, a step short
/// enough for the parts to cross at most half a cell, no early stop, and a series of frames
/// over the last turn for playback, as many as the run's size allows.
fn turn_parts(case: &mut Value, link: &ModelLink, fluid_cells: usize, notes: &mut Vec<String>) -> Result<()> {
    let nodes = case_scene::nodes(case)?;
    let narrowest = nodes.iter().flat_map(|axis| axis.windows(2).map(|w| w[1] - w[0])).fold(f64::INFINITY, f64::min);
    let porous: Vec<(String, [usize; 3], [usize; 3])> = case
        .get("porous_blocks")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
        .filter_map(|b| Some((b["name"].as_str()?.to_owned(), index3(&b["min"])?, index3(&b["max"])?)))
        .collect();
    let bodies: Vec<String> =
        case.get("bodies").and_then(Value::as_array).into_iter().flatten().filter_map(|b| b["name"].as_str().map(str::to_owned)).collect();
    let mut fastest = 0.0f64;
    let mut slowest_turn = 0.0f64;
    let rows = case.get_mut("rotating_regions").and_then(Value::as_array_mut).ok_or_else(|| bad("the case has no rotating regions"))?;
    for region in link.rotating.iter().filter(|r| r.turning) {
        let row = rows
            .iter_mut()
            .find(|row| row["name"].as_str() == Some(region.name.as_str()))
            .ok_or_else(|| bad(format!("rotating region {} is not in the case", region.name)))?;
        let (Some(min), Some(max)) = (index3(&row["min"]), index3(&row["max"])) else {
            return Err(bad(format!("rotating region {} has no cell range", region.name)));
        };
        let point = ["x", "y", "z"].map(|k| row["axis_point"][k].as_f64().unwrap_or(0.0));
        let axis = usize::from(region.axis);
        let across = |p: [f64; 3]| -> f64 { (0..3).filter(|a| *a != axis).map(|a| (p[a] - point[a]).det_powi(2)).sum::<f64>().sqrt() };
        // The parts: the region's bodies, and porous blocks inside its block (and ring).
        let mut parts: Vec<String> = region.bodies.iter().map(|b| case_scene::part_name(b)).filter(|name| bodies.contains(name)).collect();
        for (name, low, high) in &porous {
            let inside = (0..3).all(|a| min[a] <= low[a] && high[a] <= max[a]);
            let centre = [0, 1, 2].map(|a| 0.5 * (nodes[a][low[a]] + nodes[a][high[a]]));
            let ringed = region.radii_mm.is_none_or(|[inner, outer]| (inner / 1000.0..=outer / 1000.0).contains(&across(centre)));
            if inside && ringed {
                parts.push(name.clone());
            }
        }
        if parts.is_empty() {
            return Err(bad(format!("rotating region {}: none of its parts can turn through the grid", region.name)));
        }
        // The farthest any part reaches: the ring's outer radius, or the block's far corner.
        let reach = region.radii_mm.map(|[_, outer]| outer / 1000.0).unwrap_or_else(|| {
            let corners = (0..8).map(|k| [0, 1, 2].map(|a| nodes[a][if k >> a & 1 == 0 { min[a] } else { max[a] }]));
            corners.map(across).fold(0.0, f64::max)
        });
        let omega = region.rpm.abs() * std::f64::consts::TAU / 60.0;
        fastest = fastest.max(omega * reach);
        slowest_turn = slowest_turn.max(60.0 / region.rpm.abs());
        if let Some(object) = row.as_object_mut() {
            object.insert("motion".into(), json!("turning"));
            object.insert("parts".into(), json!(parts));
        }
    }
    let object = case.as_object_mut().ok_or_else(|| bad("the case must be an object"))?;
    // The flow alone: a moving solid would carry its heat.
    if object.remove("thermal").is_some() {
        notes.push("parts that move through the air are solved for the flow alone; for temperatures, turn them in the rotating frame".into());
        if let Some(blocks) = object.get_mut("porous_blocks").and_then(Value::as_array_mut) {
            for block in blocks.iter_mut().filter_map(Value::as_object_mut) {
                block.remove("power_w");
            }
        }
        if let Some(goals) = object.get_mut("goals").and_then(Value::as_array_mut) {
            let before = goals.len();
            goals.retain(|g| g["kind"].as_str().is_some_and(|k| !k.contains("temperature") && k != "patch_heat_out" && k != "equation"));
            if goals.len() < before {
                notes.push(format!("{} goals on heat (and equations) are left out", before - goals.len()));
            }
            if goals.is_empty() {
                object.remove("goals");
            }
        }
    }
    // The whole run: a turn has no settled state to stop at.
    object.remove("goal_control");
    object.insert("turbulence".into(), json!({"model": "wale"}));
    let config = object.entry("config").or_insert_with(|| json!({})).as_object_mut().ok_or_else(|| bad("config must be an object"))?;
    config.insert("bounded_convection".into(), json!(true));
    let dt = config.get("dt").and_then(Value::as_f64).filter(|v| v.is_finite() && *v > 0.0).unwrap_or(1e-2);
    let steps = case["output"]["steps"].as_u64().unwrap_or(1).max(1);
    let span = dt * steps as f64;
    let mut dt = dt;
    if fastest > 0.0 && fastest * dt > TURNING_CELLS_PER_STEP * narrowest {
        dt = TURNING_CELLS_PER_STEP * narrowest / fastest;
    }
    let cells = case_scene::nodes(case)?.iter().map(|axis| axis.len().saturating_sub(1) as u64).product::<u64>().max(1);
    let most = crate::MAX_STEPS.min(crate::MAX_WORK / cells).max(1);
    let mut steps = (span / dt - 1e-9).ceil().max(1.0) as u64;
    if steps > most {
        notes.push(format!(
            "moving the parts at most half a cell a step, the run's step limit ({most} steps) reaches {:.3} s of the {span:.3} s asked for",
            most as f64 * dt
        ));
        steps = most;
    }
    case["config"]["dt"] = json!(dt);
    // Frames over the last turn (or the run's second half, if shorter), as many as fit beside
    // the last field file, the diagnostics and the manifest (which holds the case).
    let case_bytes = serde_json::to_string(&*case).map(|s| s.len()).unwrap_or(0);
    let kept = FIELD_BYTES_PER_CELL * fluid_cells + DIAGNOSTIC_BYTES_PER_STEP * steps as usize + case_bytes + 512 * 1024;
    let per_frame = fluid_cells * 6 * 2 * 4 / 3 + 256;
    // Within the run, and within one artifact's limit too.
    let fit =
        (crate::MAX_RUN_BYTES.saturating_sub(kept) / per_frame.max(1)).min(crate::MAX_ARTIFACT_BYTES.saturating_sub(64 * 1024) / per_frame.max(1));
    let window = ((slowest_turn.min(0.5 * steps as f64 * dt)) / dt).floor().max(1.0) as u64;
    let count = (fit as u64).min(MOST_TURNING_FRAMES).min(window + 1);
    if count >= 2 {
        let every = (window / (count - 1)).max(1);
        let from = steps.saturating_sub(every * (count - 1)).max(1);
        case["motion_frames"] = json!({"from_step": from, "every_steps": every, "fields": ["velocity_m_per_s", "vorticity_per_s"]});
    } else {
        notes.push("the grid is too large to keep frames for playback within the run's size; use larger cells".into());
    }
    case["output"] = json!({"steps": steps, "output_interval": steps});
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Welded OBJ vertices and faces.
    #[derive(Default)]
    struct Obj {
        points: Vec<[f64; 3]>,
        faces: String,
    }

    impl Obj {
        fn index(&mut self, p: [f64; 3]) -> usize {
            match self.points.iter().position(|q| *q == p) {
                Some(i) => i + 1,
                None => {
                    self.points.push(p);
                    self.points.len()
                }
            }
        }
        /// A planar convex quad wound so its normal points along `outward`.
        fn quad(&mut self, mut corners: [[f64; 3]; 4], outward: [f64; 3]) {
            let [a, b, c, _] = corners;
            let (u, v) = ([0, 1, 2].map(|i| b[i] - a[i]), [0, 1, 2].map(|i| c[i] - a[i]));
            let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
            if n[0] * outward[0] + n[1] * outward[1] + n[2] * outward[2] < 0.0 {
                corners.reverse();
            }
            let ids = corners.map(|p| self.index(p));
            self.faces.push_str(&format!("f {} {} {} {}\n", ids[0], ids[1], ids[2], ids[3]));
        }
        fn text(&self, name: &str) -> String {
            let mut text = format!("o {name}\n");
            for p in &self.points {
                text.push_str(&format!("v {} {} {}\n", p[0], p[1], p[2]));
            }
            text + &self.faces
        }
    }

    /// A square duct along x, 100 mm long, 40 × 40 mm outside with 4 mm walls, open at both
    /// ends: volume 100 × (40² − 32²) = 57 600 mm³.
    fn duct() -> ModelInput {
        let mut obj = Obj::default();
        let (l, o, i0, i1) = (100.0, 40.0, 4.0, 36.0);
        // Outer walls, then inner walls facing the channel.
        for (lo, hi, sign) in [(0.0, o, 1.0), (i0, i1, -1.0)] {
            obj.quad([[0.0, lo, lo], [l, lo, lo], [l, hi, lo], [0.0, hi, lo]], [0.0, 0.0, -sign]);
            obj.quad([[0.0, lo, hi], [l, lo, hi], [l, hi, hi], [0.0, hi, hi]], [0.0, 0.0, sign]);
            obj.quad([[0.0, lo, lo], [l, lo, lo], [l, lo, hi], [0.0, lo, hi]], [0.0, -sign, 0.0]);
            obj.quad([[0.0, hi, lo], [l, hi, lo], [l, hi, hi], [0.0, hi, hi]], [0.0, sign, 0.0]);
        }
        // The two end frames, mitred like a picture frame so every edge is shared by two faces.
        for (x, nx) in [(0.0, -1.0), (l, 1.0)] {
            let p = |y: f64, z: f64| [x, y, z];
            obj.quad([p(0.0, 0.0), p(o, 0.0), p(i1, i0), p(i0, i0)], [nx, 0.0, 0.0]);
            obj.quad([p(0.0, o), p(i0, i1), p(i1, i1), p(o, o)], [nx, 0.0, 0.0]);
            obj.quad([p(0.0, 0.0), p(i0, i0), p(i0, i1), p(0.0, o)], [nx, 0.0, 0.0]);
            obj.quad([p(o, 0.0), p(o, o), p(i1, i1), p(i1, i0)], [nx, 0.0, 0.0]);
        }
        ModelInput {
            obj: obj.text("Duct"),
            bounds_mm: [[0.0; 3], [l, o, o]],
            volume_mm3: l * (o * o - 32.0 * 32.0),
            faces: vec![],
            porous_boxes: vec![],
        }
    }

    fn channel() -> Value {
        serde_json::from_str(include_str!("../data/templates/flow-channel.json")).unwrap_or(Value::Null)
    }

    fn end(x: f64, nx: f64) -> ResolvedFace {
        ResolvedFace { plane: Some(([nx, 0.0, 0.0], [x, 20.0, 2.0])), body: "Duct".into(), ..Default::default() }
    }

    fn link(openings: &[(&str, OpeningRole)]) -> ModelLink {
        ModelLink {
            cell_mm: Some(4.0),
            openings: openings
                .iter()
                .map(|(name, role)| Opening {
                    name: (*name).into(),
                    face: FaceRef { body: "Duct".into(), face: format!("{name} face") },
                    role: *role,
                })
                .collect(),
            ..Default::default()
        }
    }

    /// The environment of an external study: the air around the duct (a breeze from -x, open
    /// downwind and above, a floor), thin walls closed, dust counted where it enters the duct's
    /// inside, and a climate condition setting the air's temperature, the breeze and the dust.
    #[test]
    fn environment_and_a_climate_condition_go_into_the_case() {
        use crate::environment::{BreezeFrom, ClimateCondition, DustEntry, ModelDust, ModelSurroundings, default_sizes};
        let mut study = ModelLink {
            analysis: Analysis::External,
            margin_mm: 8.0,
            cell_mm: Some(4.0),
            close_thin_walls: true,
            surroundings: Some(ModelSurroundings { breeze_m_per_s: 0.2, breeze_from: BreezeFrom::MinusX, floor: true }),
            dust: Some(ModelDust {
                concentration_mg_per_m3: 0.5,
                sizes: default_sizes(),
                density_kg_per_m3: 2000.0,
                particles_per_size: 100,
                entry: DustEntry::Box { low_mm: [0.0, 4.0, 4.0], high_mm: [100.0, 36.0, 36.0] },
                max_time_s: 600.0,
            }),
            heat: Some(ModelHeat { buoyancy: Some(ModelBuoyancy::AIR), ..Default::default() }),
            ..Default::default()
        };
        let built = build(&channel(), &study, &duct()).unwrap();
        let case = &built.case;
        let role = |key: &str, patch: &str| {
            case[key].as_array().into_iter().flatten().find(|r| r["patch"] == patch).map(|r| r["kind"].as_str().unwrap_or_default().to_string())
        };
        assert_eq!(role("velocity_boundaries", "left").as_deref(), Some("fixed_value"));
        assert_eq!(case["velocity_boundaries"].as_array().unwrap().iter().find(|r| r["patch"] == "left").unwrap()["value"]["x"], 0.2);
        assert_eq!(role("pressure_boundaries", "right").as_deref(), Some("fixed_value"));
        assert_eq!(role("pressure_boundaries", "back").as_deref(), Some("fixed_value"), "open above");
        assert_eq!(role("velocity_boundaries", "bottom").as_deref(), Some("slip"));
        assert_eq!(role("velocity_boundaries", "front").as_deref(), Some("fixed_value"), "the floor");
        assert!(case["bodies"].as_array().unwrap().iter().all(|b| b["lumped"] == true));
        // The dust box in the domain's metres: the design's box less the domain's origin.
        let origin = built.origin_mm;
        assert_eq!(case["dust"]["release"], "box");
        let low = case["dust"]["release_box"]["min_m"][1].as_f64().unwrap();
        assert!((low - (4.0 - origin[1]) / 1000.0).abs() < 1e-12, "{low}");
        let total: f64 = case["dust"]["classes"].as_array().unwrap().iter().map(|c| c["concentration_kg_per_m3"].as_f64().unwrap()).sum();
        assert!((total - 0.5e-6).abs() < 1e-15);
        assert!(crate::airflow::requirements(case).iter().any(|r| r.capability == "dust_deposition_v1"));
        // A condition: 30 °C air, a stronger breeze and more dust.
        study.condition = Some((
            "mp-study-1".into(),
            ClimateCondition {
                name: "summer afternoon".into(),
                hours_per_year: 547.5,
                ambient_c: 30.0,
                dew_point_c: 13.0,
                breeze_m_per_s: Some(0.4),
                dust_mg_per_m3: Some(1.2),
            },
        ));
        let built = build(&channel(), &study, &duct()).unwrap();
        let case = &built.case;
        assert!((case["thermal"]["inflow_temperature_k"].as_f64().unwrap() - 303.15).abs() < 1e-9);
        assert!((case["thermal"]["buoyancy"]["reference_temperature_k"].as_f64().unwrap() - 303.15).abs() < 1e-9);
        assert!((case["thermal"]["buoyancy"]["expansion_per_k"].as_f64().unwrap() - 1.0 / 303.15).abs() < 1e-12);
        assert_eq!(case["velocity_boundaries"].as_array().unwrap().iter().find(|r| r["patch"] == "left").unwrap()["value"]["x"], 0.4);
        let total: f64 = case["dust"]["classes"].as_array().unwrap().iter().map(|c| c["concentration_kg_per_m3"].as_f64().unwrap()).sum();
        assert!((total - 1.2e-6).abs() < 1e-15);
        assert!((case["dust"]["temperature_k"].as_f64().unwrap() - 303.15).abs() < 1e-9);
        // Without a climate the study keeps its own run settings; with one, the climate's time
        // step and air time, and the results alone.
        assert!(case.get("results_only").is_none());
        study.climate = Some(crate::environment::ModelClimate::new(vec![study.condition.clone().unwrap().1]));
        let built = build(&channel(), &study, &duct()).unwrap();
        let case = &built.case;
        assert_eq!(case["results_only"], true);
        assert_eq!(case["config"]["dt"], 0.02);
        assert_eq!(case["output"]["steps"], 1000);
        // The build is stamped with the link as stored, condition and all, so a study made for
        // a condition counts as built from the model as it is.
        assert_eq!(built.digest, duct().digest(&study).unwrap());
        // Surroundings belong to studies of the air around the model.
        study.analysis = Analysis::Internal;
        assert!(build(&channel(), &study, &duct()).is_err());
    }

    /// Heat transfer in a study of the model: the duct conducts with its material and power,
    /// one inner wall releases heat, the inlet end holds a temperature, a wall goal on an inner
    /// face still works with heat on, and body temperature goals read the duct.
    #[test]
    fn heat_goes_on_the_bodies_their_faces_and_the_domain_boundary() {
        let inlet = OpeningRole::Inlet { speed_m_per_s: 0.5 };
        let outlet = OpeningRole::Outlet { pressure_m2_per_s2: 0.0 };
        let mut heated = link(&[("in", inlet), ("out", outlet)]);
        let face = |name: &str| FaceRef { body: "Duct".into(), face: name.into() };
        let goal = |name: &str, kind, face: Option<FaceRef>, body: Option<&str>| ModelGoal {
            name: name.into(),
            kind,
            face,
            point_mm: (kind == ModelGoalKind::PointTemperature).then_some([50.0, 20.0, 20.0]),
            expression: None,
            body: body.map(str::to_string),
        };
        heated.goals = vec![
            goal("wall_p", ModelGoalKind::FaceMeanPressure, Some(face("inner y")), None),
            goal("duct_max", ModelGoalKind::BodyMaxTemperature, None, Some("Duct")),
            goal("duct_mean", ModelGoalKind::BodyMeanTemperature, None, Some("Duct")),
            goal("mid_t", ModelGoalKind::PointTemperature, None, None),
        ];
        heated.heat = Some(ModelHeat {
            inflow_temperature_k: 300.0,
            materials: vec![BodyHeat {
                body: "Duct".into(),
                conductivity_w_per_m_k: 200.0,
                power_w: 1.0,
                density_kg_per_m3: Some(2700.0),
                specific_heat_j_per_kg_k: Some(900.0),
                max_temperature_k: Some(360.0),
            }],
            face_sources: vec![FaceHeat { name: "heater".into(), face: face("inner y"), power_w: 5.0 }],
            face_conditions: vec![FaceThermal {
                name: "hot inlet".into(),
                face: face("in face"),
                condition: ThermalFace::Temperature { temperature_k: 310.0 },
            }],
            ..Default::default()
        });
        let mut input = duct();
        let inner =
            ResolvedFace { name: "inner y".into(), body: "Duct".into(), triangles: vec![12, 13], plane: Some(([0.0, 1.0, 0.0], [50.0, 4.0, 20.0])) };
        input.faces = vec![
            ResolvedFace { name: "in".into(), ..end(0.0, -1.0) },
            ResolvedFace { name: "out".into(), ..end(100.0, 1.0) },
            inner.clone(),
            ResolvedFace { name: "heater".into(), ..inner.clone() },
            ResolvedFace { name: "hot inlet".into(), ..end(0.0, -1.0) },
        ];
        let built = build(&channel(), &heated, &input).expect("build");
        assert!(built.issues.is_empty(), "{:?}", built.issues);
        if let Ok(path) = std::env::var("SC_DUMP_HEATED") {
            let _ = std::fs::write(path, built.case.to_string());
        }
        let thermal = &built.case["thermal"];
        // Power, capacity and conductivity by what each cell holds (`partial_cells_v1`).
        assert_eq!(thermal["partial_cells"], serde_json::json!(true));
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "partial_cells_v1"));
        assert_eq!(thermal["inflow_temperature_k"], serde_json::json!(300.0));
        assert_eq!(
            thermal["solids"],
            serde_json::json!([{
                "obstacle": "Duct", "conductivity_w_per_m_k": [200.0, 200.0, 200.0], "power_w": 1.0,
                "density_kg_per_m3": 2700.0, "specific_heat_j_per_kg_k": 900.0, "max_temperature_k": 360.0
            }])
        );
        // An optical run's light adds to the body's own power; what it leaves elsewhere is noted.
        let mut lit = heated.clone();
        if let Some(heat) = &mut lit.heat {
            let absorbed_w = [("Duct".to_string(), 0.25), ("Lamp".to_string(), 0.5)].into();
            heat.light = Some(LightHeat { study: "mp-study-2".into(), run_id: "run-1".into(), absorbed_w });
        }
        let warmed = build(&channel(), &lit, &input).expect("build");
        assert_eq!(warmed.case["thermal"]["solids"][0]["power_w"], serde_json::json!(1.25));
        assert!(warmed.notes.iter().any(|n| n.contains("Lamp")), "{:?}", warmed.notes);
        assert_eq!(thermal["face_sources"], serde_json::json!([{"name": "heater", "body": "Duct", "triangles": [12, 13], "power_w": 5.0}]));
        assert_eq!(thermal["boundaries"], serde_json::json!([{"patch": "left", "condition": {"kind": "temperature", "temperature_k": 310.0}}]));
        let goals = built.case["goals"].as_array().cloned().unwrap_or_default();
        let kinds: Vec<&str> = goals.iter().filter_map(|g| g["kind"].as_str()).collect();
        assert_eq!(kinds, ["patch_mean_pressure", "solid_max_temperature", "solid_mean_temperature", "point_temperature"]);
        assert_eq!(goals[1]["target"], "Duct");
        let needs: Vec<&str> = crate::airflow::requirements(&built.case).iter().map(|r| r.capability).collect();
        assert!(needs.contains(&"face_heat_sources_v1") && needs.contains(&"conjugate_heat_v1"), "{needs:?}");
        // Heat settings are part of the digest.
        let mut hotter = heated.clone();
        if let Some(heat) = hotter.heat.as_mut() {
            heat.inflow_temperature_k = 320.0;
        }
        assert_ne!(built.digest, input.digest(&hotter).expect("digest"));
        // Without a material the duct conducts like the starter material, and says so.
        let mut bare = heated.clone();
        if let Some(heat) = bare.heat.as_mut() {
            heat.materials.clear();
        }
        let starter = build(&channel(), &bare, &input).expect("starter");
        assert_eq!(starter.case["thermal"]["solids"][0]["conductivity_w_per_m_k"], serde_json::json!([1.0, 1.0, 1.0]));
        assert!(starter.notes.iter().any(|n| n.contains("starter material")), "{:?}", starter.notes);
        // A thermal condition on a face inside the domain is refused with the reason; a material
        // on a body the study does not hold (a part a selection or a size limit left out) is kept
        // and noted.
        let mut inside = input.clone();
        inside.faces[4] = ResolvedFace { name: "hot inlet".into(), ..inner.clone() };
        let why = build(&channel(), &heated, &inside).expect_err("inside").to_string();
        assert!(why.contains("domain boundary"), "{why}");
        let mut stranger = heated.clone();
        if let Some(heat) = stranger.heat.as_mut() {
            heat.materials[0].body = "Lid".into();
        }
        let left = build(&channel(), &stranger, &input).expect("a left-out part's material is kept");
        assert!(left.notes.iter().any(|n| n.starts_with("Lid have a material but the study leaves them out")), "{:?}", left.notes);
        assert_eq!(left.case["thermal"]["solids"][0]["conductivity_w_per_m_k"], serde_json::json!([1.0, 1.0, 1.0]), "the duct itself has none now");
        // Temperature goals need heat on.
        let mut cold = heated.clone();
        cold.heat = None;
        assert!(cold.validate().expect_err("cold").to_string().contains("heat transfer on"));
    }

    /// The mesh level scales the automatic cells (each level by √2, 3 is automatic), a typed
    /// cell size wins over it, and a region of the design refines the cells it overlaps.
    #[test]
    fn mesh_levels_scale_the_automatic_cells_and_regions_refine_a_box() {
        let mut auto = link(&[]);
        auto.cell_mm = None;
        let cells = |link: &ModelLink| -> usize {
            let built = build(&channel(), link, &duct()).expect("build");
            built.case["mesh"]["dimensions"].as_array().into_iter().flatten().filter_map(Value::as_u64).product::<u64>() as usize
        };
        let automatic = cells(&auto);
        let mut level = auto.clone();
        level.mesh_level = Some(AUTOMATIC_MESH_LEVEL);
        assert_eq!(cells(&level), automatic);
        level.mesh_level = Some(5);
        let finer = cells(&level);
        level.mesh_level = Some(1);
        let coarser = cells(&level);
        // The automatic cells make the duct's 4 mm walls two cells thick: 2 mm, 50 × 20 × 20.
        assert_eq!(automatic, 50 * 20 * 20);
        // Two levels double the cell size: about an eighth of the cells (whole cells per axis).
        // Two levels finer would be eight times as many, past the cell limit, which caps them.
        assert!(coarser * 5 < automatic, "{coarser} {automatic}");
        assert!(finer > automatic && finer as u64 <= crate::MAX_CELLS, "{automatic} {finer}");
        level.cell_mm = Some(4.0);
        assert_eq!(cells(&level), 25 * 10 * 10, "a typed cell size wins");
        level.mesh_level = Some(9);
        assert!(level.validate().is_err());
        assert!((cell_scale(5) - 0.5).abs() < 1e-12 && (cell_scale(1) - 2.0).abs() < 1e-12);
        // A region from x = 40 to 60 mm splits the five 4 mm cells it overlaps along x, and
        // every cell along y and z (the box spans the duct's section).
        let mut region = link(&[]);
        region.refinements = vec![Refinement {
            name: "adapt_1".into(),
            target: RefineTarget::Region { low_mm: [41.0, 1.0, 1.0], high_mm: [59.0, 39.0, 39.0] },
            factor: 2,
            margin_cells: 0.0,
        }];
        let built = build(&channel(), &region, &duct()).expect("region");
        assert_eq!(built.case["mesh"]["dimensions"], serde_json::json!([30, 20, 20]));
        region.refinements[0].target = RefineTarget::Region { low_mm: [60.0, 1.0, 1.0], high_mm: [40.0, 39.0, 39.0] };
        assert!(region.validate().is_err());
    }

    /// A fan on the duct's inlet end blows against the outlet, and global goals read the whole
    /// fluid.
    #[test]
    fn a_fan_on_an_end_face_and_global_goals() {
        let outlet = OpeningRole::Outlet { pressure_m2_per_s2: 0.0 };
        let mut fanned = link(&[("out", outlet)]);
        let curve = vec![[0.0, 4.0], [4e-4, 3.0], [1e-3, 0.0]];
        fanned.fan =
            Some(ModelFan { name: "blower".into(), face: FaceRef { body: "Duct".into(), face: "left end".into() }, curve, total_pressure: false });
        let global = |name: &str, kind| ModelGoal { name: name.into(), kind, face: None, point_mm: None, expression: None, body: None };
        fanned.goals = vec![global("v_max", ModelGoalKind::GlobalMaxSpeed), global("p_mean", ModelGoalKind::GlobalMeanPressure)];
        let mut input = duct();
        input.faces = vec![ResolvedFace { name: "out".into(), ..end(100.0, 1.0) }, ResolvedFace { name: "left end".into(), ..end(0.0, -1.0) }];
        let built = build(&channel(), &fanned, &input).expect("fan");
        assert!(built.issues.is_empty(), "{:?}", built.issues);
        let fan = &built.case["fan"];
        assert_eq!((fan["patch"].clone(), fan["reference_patch"].clone()), (serde_json::json!("left"), serde_json::json!("right")));
        assert_eq!(fan["curve"][1], serde_json::json!({"volume_flow_m3_per_s": 4e-4, "pressure_rise_pa": 3.0}));
        let rows = |key: &str| built.case[key].as_array().into_iter().flatten().filter(|r| r["patch"] == "left").count();
        assert_eq!(rows("velocity_boundaries") + rows("pressure_boundaries"), 0, "the fan owns its face");
        assert_eq!(
            built.case["goals"],
            serde_json::json!([{"name": "v_max", "kind": "global_max_speed"}, {"name": "p_mean", "kind": "global_mean_pressure"}])
        );
        let needs: Vec<&str> = crate::airflow::requirements(&built.case).iter().map(|r| r.capability).collect();
        assert!(needs.contains(&"fan_curve_v1") && needs.contains(&"goals_v3"), "{needs:?}");
        // Without an outlet the fan has nothing to blow against; a rising curve is refused.
        let mut alone = fanned.clone();
        alone.openings.clear();
        let mut lone = input.clone();
        lone.faces.remove(0);
        assert!(build(&channel(), &alone, &lone).expect_err("alone").to_string().contains("outlet"));
        if let Some(fan) = fanned.fan.as_mut() {
            fan.curve = vec![[0.0, 1.0], [1e-3, 2.0]];
        }
        assert!(fanned.validate().is_err());
        // Global temperatures need heat on.
        let mut hot = link(&[]);
        hot.goals = vec![global("t_max", ModelGoalKind::GlobalMaxFluidTemperature)];
        assert!(hot.validate().is_err());
    }

    #[test]
    fn an_internal_duct_takes_its_box_and_opens_its_end_faces() {
        let inlet = OpeningRole::Inlet { speed_m_per_s: 0.5 };
        let outlet = OpeningRole::Outlet { pressure_m2_per_s2: 0.0 };
        let link = link(&[("in", inlet), ("out", outlet)]);
        let mut input = duct();
        input.faces = vec![ResolvedFace { name: "in".into(), ..end(0.0, -1.0) }, ResolvedFace { name: "out".into(), ..end(100.0, 1.0) }];
        let built = build(&channel(), &link, &input).expect("build");
        assert!(built.issues.is_empty(), "{:?}", built.issues);
        // The domain is the duct's box exactly, in 4 mm cells: 25 × 10 × 10.
        assert_eq!(built.case["mesh"]["dimensions"], serde_json::json!([25, 10, 10]));
        assert_eq!(built.origin_mm, [0.0; 3]);
        assert_eq!(built.placed, vec![("in".to_string(), "left".to_string()), ("out".to_string(), "right".to_string())]);
        // The 4 mm walls are one cell each, so the grid holds the duct's volume exactly.
        assert!((built.solid_fraction - 1.0).abs() < 1e-9, "{}", built.solid_fraction);
        assert_eq!(built.fluid_regions, 1);
        // Air no opening reaches would be filled: the solver is told which sides open.
        assert_eq!(built.case["mesh"]["open_sides"], serde_json::json!(["left", "right"]));
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "closed_air_fill_v1"));
        // With cut cells the processor fills none, but the graphics card does: its cut cells are
        // the lattice's own, and what it solves on the grid keeps the grid's whole cells.
        let mut cut = link.clone();
        cut.cut_cells = true;
        assert_eq!(build(&channel(), &cut, &input).expect("cut cells").case["mesh"].get("open_sides"), None);
        cut.gpu_refine = Some(2);
        assert_eq!(build(&channel(), &cut, &input).expect("cut cells on the card").case["mesh"]["open_sides"], serde_json::json!(["left", "right"]));
        // Only the run's end is written: the start is no result.
        assert_eq!(built.case["skip_initial_frame"], true);
        // Inflow along +x on the left, ambient pressure on the right. The duct's walls cover
        // the other four domain faces entirely, so no fluid touches them and they take no
        // condition (the solver refuses one on a face without fluid).
        let velocity = |patch: &str| built.case["velocity_boundaries"].as_array().into_iter().flatten().find(|r| r["patch"] == patch).cloned();
        assert_eq!(velocity("left").map(|r| r["value"]["x"].clone()), Some(serde_json::json!(0.5)));
        assert_eq!(velocity("right").map(|r| r["kind"].clone()), Some(serde_json::json!("zero_gradient")));
        for patch in ["bottom", "top", "front", "back"] {
            assert_eq!(velocity(patch), None, "{patch}");
            let pressure = built.case["pressure_boundaries"].as_array().into_iter().flatten().find(|r| r["patch"] == patch).cloned();
            assert_eq!(pressure, None, "{patch}");
        }
        // The same input gives the same digest; another setting gives another.
        assert_eq!(built.digest, input.digest(&link).expect("digest"));
        let mut finer = link.clone();
        finer.cell_mm = Some(2.0);
        assert_ne!(built.digest, input.digest(&finer).expect("digest"));
    }

    #[test]
    fn a_face_inside_the_domain_becomes_a_patch_on_its_body() {
        let outlet = OpeningRole::Outlet { pressure_m2_per_s2: 0.0 };
        let mut input = duct();
        // The inner channel wall at y = 4 mm faces into the fluid, inside the domain: quad 6 of
        // the duct, its triangles 12 and 13, outward along +y.
        input.faces = vec![ResolvedFace {
            name: "Side vent".into(),
            plane: Some(([0.0, 1.0, 0.0], [50.0, 4.0, 20.0])),
            body: "Duct".into(),
            triangles: vec![12, 13],
        }];
        let built = build(&channel(), &link(&[("Side vent", outlet)]), &input).expect("inside");
        assert!(built.issues.is_empty(), "{:?}", built.issues);
        assert_eq!(built.placed, vec![("Side vent".to_string(), "Side_vent".to_string())]);
        // Air may come in through a face inside the domain, so none is filled for want of a side.
        assert_eq!(built.case["mesh"].get("open_sides"), None);
        assert_eq!(built.case["face_conditions"], serde_json::json!([{"name":"Side_vent","body":"Duct","triangles":[12,13]}]));
        let pressure = built.case["pressure_boundaries"].as_array().into_iter().flatten().find(|r| r["patch"] == "Side_vent").cloned();
        assert_eq!(pressure, Some(serde_json::json!({"patch":"Side_vent","kind":"fixed_value","value":0.0})));
        // An inlet there blows along the face's outward normal, into the channel.
        let inlet = OpeningRole::Inlet { speed_m_per_s: 0.5 };
        let built = build(&channel(), &link(&[("Side vent", inlet)]), &input).expect("inlet");
        let velocity = built.case["velocity_boundaries"].as_array().into_iter().flatten().find(|r| r["patch"] == "Side_vent").cloned();
        assert_eq!(velocity.map(|r| r["value"].clone()), Some(serde_json::json!({"x":0.0,"y":0.5,"z":0.0})));
        // On the graphics card the inlet stays on its face, and asks for the card's.
        let mut card = link(&[("Side vent", inlet)]);
        card.gpu_refine = Some(2);
        let on_card = build(&channel(), &card, &input).expect("a face inlet on the card");
        assert_eq!(on_card.case["face_conditions"], built.case["face_conditions"]);
        assert!(crate::airflow::requirements(&on_card.case).iter().any(|r| r.capability == "gpu_lattice_faces_v1"));
        card.cut_cells = true;
        assert!(build(&channel(), &card, &input).is_err(), "cut cells with a face inlet went to the card");
        // Building again without the condition leaves none of it behind.
        let mut without = duct();
        without.faces = vec![];
        let rebuilt = build(&built.case, &link(&[]), &without).expect("rebuild");
        assert_eq!(rebuilt.case.get("face_conditions"), None);
        let rows = |key: &str| rebuilt.case[key].as_array().into_iter().flatten().filter(|r| r["patch"] == "Side_vent").count();
        assert_eq!(rows("velocity_boundaries") + rows("pressure_boundaries"), 0);
        // The same outlet with heat transfer is refused, not left uncoupled.
        let mut heated = link(&[("Side vent", outlet)]);
        heated.heat = Some(ModelHeat::default());
        let why = build(&channel(), &heated, &input).expect_err("thermal").to_string();
        assert!(why.contains("heat transfer"), "{why}");
    }

    #[test]
    fn faces_without_triangles_and_clashes_are_refused() {
        let inlet = OpeningRole::Inlet { speed_m_per_s: 0.5 };
        let mut input = duct();
        // A face the tessellation does not hold (a curved face too small to keep, say).
        input.faces = vec![ResolvedFace { name: "in".into(), body: "Duct".into(), ..Default::default() }];
        let why = build(&channel(), &link(&[("in", inlet)]), &input).expect_err("no triangles").to_string();
        assert!(why.contains("no triangles"), "{why}");
        // Two faces on the left domain face with different conditions.
        let wall = OpeningRole::Wall;
        input.faces = vec![ResolvedFace { name: "a".into(), ..end(0.0, -1.0) }, ResolvedFace { name: "b".into(), ..end(0.0, -1.0) }];
        let why = build(&channel(), &link(&[("a", inlet), ("b", wall)]), &input).expect_err("clash").to_string();
        assert!(why.contains("same domain face"), "{why}");
        // A study with no conditions builds, sealed, and says so.
        input.faces = vec![];
        let sealed = build(&channel(), &link(&[]), &input).expect("sealed");
        assert!(sealed.notes.iter().any(|n| n.contains("sealed")), "{:?}", sealed.notes);
    }

    #[test]
    fn refinements_split_the_cells_around_a_body_or_a_face_and_refit_the_time_step() {
        let mut around_body = link(&[]);
        around_body.refinements =
            vec![Refinement { name: "all".into(), target: RefineTarget::Body { body: "Duct".into() }, factor: 2, margin_cells: 0.0 }];
        let built = build(&channel(), &around_body, &duct()).expect("body");
        // The duct fills the domain's box, so every 4 mm cell is split in two along each axis.
        assert_eq!(built.case["mesh"]["dimensions"], serde_json::json!([50, 20, 20]));
        assert!((built.solid_fraction - 1.0).abs() < 1e-9, "{}", built.solid_fraction);
        // The step is fitted to the 4 mm cells (0.002 s ÷ 19, see case_scene) and then to the
        // 2 mm ones: their limit 0.4 × 0.002² / (3 × 0.02) = 2.667e-5 s divides it by
        // ⌈1.0526e-4 / 2.667e-5⌉ = 4.
        assert!((built.case["config"]["dt"].as_f64().unwrap_or(0.0) - 0.002 / 76.0).abs() < 1e-15, "{}", built.case["config"]["dt"]);
        // Around the inner wall at y = 4 mm only (margin 0): the two y cells meeting it (0..4 and
        // 4..8 mm) split, 10 → 12; along x the wall runs the whole length (25 → 50), along z it
        // covers the 8 cells from 4 to 36 mm (10 → 18).
        let mut around_face = link(&[]);
        let wall = FaceRef { body: "Duct".into(), face: "inner y".into() };
        around_face.refinements = vec![Refinement { name: "wall".into(), target: RefineTarget::Face { face: wall }, factor: 2, margin_cells: 0.0 }];
        let mut input = duct();
        input.faces = vec![ResolvedFace { name: "inner y".into(), body: "Duct".into(), triangles: vec![12, 13], ..Default::default() }];
        let built = build(&channel(), &around_face, &input).expect("face");
        let dims = built.case["mesh"]["dimensions"].clone();
        assert_eq!(dims[1], serde_json::json!(12), "{dims}");
        assert_eq!((dims[0].clone(), dims[2].clone()), (serde_json::json!(50), serde_json::json!(18)), "{dims}");
    }

    /// A study's fluid and run length: air's viscosity and density go in, the time step follows
    /// from the 4 mm cells and the speed (no inlet: 0.05 m/s, twice that the fastest), and the
    /// run takes the steps that reach its end time, stopping early once a goal settles. A study
    /// without `flow` keeps its template's (0.02 m²/s, 0.002 s, 12 steps).
    #[test]
    fn a_study_simulates_its_fluid_for_its_end_time_and_stops_once_settled() {
        let mut air = link(&[]);
        air.flow = Some(ModelFlow::AIR);
        let built = build(&channel(), &air, &duct()).expect("air");
        let case = &built.case;
        assert_eq!(case["config"]["kinematic_viscosity"], serde_json::json!(1.5e-5));
        assert_eq!(case["config"]["density"], serde_json::json!(1.2));
        assert_eq!(
            (case["config"]["scaled_momentum"].clone(), case["config"]["piso_neighbour_update"].clone()),
            (serde_json::json!(true), serde_json::json!(true))
        );
        let needs: Vec<&str> = crate::airflow::requirements(case).iter().map(|r| r.capability).collect();
        assert!(needs.contains(&"scaled_momentum_v1") && needs.contains(&"piso_neighbour_update_v1"), "{needs:?}");
        // Courant: 0.4 / (0.1 m/s × 3 / 0.004 m) = 5.333e-3 s; diffusion: 0.4 / (1.5e-5 × 3 /
        // 0.004²) = 0.142 s. The smaller wins, and 2 s takes ⌈375⌉ steps of it.
        let dt = case["config"]["dt"].as_f64().unwrap_or(0.0);
        assert!((dt - 0.4 / 75.0).abs() < 1e-15, "{dt}");
        let steps = case["output"]["steps"].as_u64().unwrap_or(0);
        assert!((375..=376).contains(&steps), "{steps}");
        assert!(steps as f64 * dt >= 2.0 - 1e-12);
        // No goal of its own: it watches the mean speed and stops once that settles to 0.1 %.
        assert_eq!(case["goals"][0]["name"], SETTLE_GOAL);
        assert_eq!(case["goal_control"]["stop_when_converged"], true);
        assert_eq!(case["goal_control"]["relative_tolerance"], serde_json::json!(1e-3));
        assert!(built.notes.iter().all(|n| n.contains("sealed in")), "{:?}", built.notes);
        // Run to the end, watching nothing.
        let mut to_the_end = air.clone();
        to_the_end.flow = Some(ModelFlow { converge_tolerance: None, ..ModelFlow::AIR });
        let built = build(&channel(), &to_the_end, &duct()).expect("to the end");
        assert!(built.case.get("goals").is_none() && built.case.get("goal_control").is_none());
        // Past the step limit: it says how far it gets.
        let mut long = air.clone();
        long.flow = Some(ModelFlow { end_time_s: 1000.0, ..ModelFlow::AIR });
        let built = build(&channel(), &long, &duct()).expect("long");
        // 2 500 cells: the step limit (20 000) comes before the work limit (50e6 / 2 500).
        assert_eq!(built.case["output"]["steps"].as_u64(), Some(crate::MAX_STEPS));
        assert!(built.notes.iter().any(|n| n.contains("step limit")), "{:?}", built.notes);
        // A chosen time step, 0.05 s instead of the automatic 5.333e-3 s: 2 s in 40 steps, with a
        // note to check it against a shorter one.
        let mut chosen = air.clone();
        chosen.flow = Some(ModelFlow { time_step_s: Some(0.05), ..ModelFlow::AIR });
        let built = build(&channel(), &chosen, &duct()).expect("chosen step");
        assert_eq!(built.case["config"]["dt"], serde_json::json!(0.05));
        assert_eq!(built.case["output"]["steps"].as_u64(), Some(40));
        assert!(built.notes.iter().any(|n| n.contains("times the automatic")), "{:?}", built.notes);
        // Studies saved before keep the template's fluid and steps (12, fitted to the 4 mm cells
        // as before: 228, see `refinements_split_the_cells_around_a_body_or_a_face_and_refit_the_time_step`).
        let old = build(&channel(), &link(&[]), &duct()).expect("old");
        assert_eq!(old.case["config"]["kinematic_viscosity"], serde_json::json!(0.02));
        assert_eq!(old.case["output"]["steps"].as_u64(), Some(228));
        // Nonsense is refused.
        for bad in [
            ModelFlow { kinematic_viscosity_m2_per_s: 0.0, ..ModelFlow::AIR },
            ModelFlow { density_kg_per_m3: f64::NAN, ..ModelFlow::AIR },
            ModelFlow { end_time_s: -1.0, ..ModelFlow::AIR },
            ModelFlow { converge_tolerance: Some(0.9), ..ModelFlow::AIR },
            ModelFlow { time_step_s: Some(0.0), ..ModelFlow::AIR },
            ModelFlow { time_step_s: Some(5.0), ..ModelFlow::AIR },
            ModelFlow { time_step_s: Some(f64::INFINITY), ..ModelFlow::AIR },
        ] {
            let mut l = link(&[]);
            l.flow = Some(bad);
            assert!(l.validate().is_err(), "{bad:?}");
        }
    }

    /// Natural convection: the thermal block carries gravity, the expansion and the inflow as the
    /// reference temperature, the run's time step follows the speed buoyancy can reach in the
    /// duct's 100 mm (√(9.81 × 3.41e-3 × 50 × 0.1) = 0.41 m/s, twice that the fastest), and a
    /// body without a heat capacity is named.
    #[test]
    fn natural_convection_drives_the_flow_and_sets_the_time_step() {
        let mut hot = link(&[]);
        hot.flow = Some(ModelFlow::AIR);
        hot.heat = Some(ModelHeat {
            materials: vec![BodyHeat {
                body: "Duct".into(),
                conductivity_w_per_m_k: 200.0,
                power_w: 2.0,
                density_kg_per_m3: None,
                specific_heat_j_per_kg_k: None,
                max_temperature_k: None,
            }],
            buoyancy: Some(ModelBuoyancy::AIR),
            ..Default::default()
        });
        let built = build(&channel(), &hot, &duct()).expect("buoyant");
        let thermal = &built.case["thermal"];
        assert_eq!(thermal["buoyancy"]["gravity_m_per_s2"], serde_json::json!([0.0, 0.0, -9.81]));
        assert_eq!(thermal["buoyancy"]["reference_temperature_k"], thermal["inflow_temperature_k"]);
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "natural_convection_v1"));
        let speed = (9.81f64 / 293.15 * 50.0 * 0.1).sqrt();
        let dt = built.case["config"]["dt"].as_f64().unwrap_or(0.0);
        assert!((dt - 0.4 / (2.0 * speed * 750.0)).abs() < 1e-12, "{dt}");
        assert!(built.notes.iter().any(|n| n.contains("Duct have no density")), "{:?}", built.notes);
        // Bad settings are refused.
        let mut bad = hot.clone();
        if let Some(h) = bad.heat.as_mut() {
            h.buoyancy = Some(ModelBuoyancy { expansion_per_k: 0.0, ..ModelBuoyancy::AIR });
        }
        assert!(bad.validate().is_err());
    }

    /// A porous brick across the duct's channel, x 40 to 60 and y, z 4 to 36 mm: on 4 mm cells
    /// the centres inside are x 42…58 (cells 10 to 14) and y, z 6…34 (cells 1 to 8), half-open
    /// [10, 15) and [1, 9); a brick thinner than a cell is refused.
    #[test]
    fn a_porous_body_becomes_a_block_of_the_cells_in_its_box() {
        let mut porous = link(&[]);
        porous.porous = vec![ModelPorous { body: "Brick".into(), viscous_resistance_per_m2: 1e6, inertial_resistance_per_m: 50.0, power_w: None }];
        let mut input = duct();
        input.porous_boxes = vec![("Brick".into(), [[40.0, 4.0, 4.0], [60.0, 36.0, 36.0]])];
        let built = build(&channel(), &porous, &input).expect("porous");
        assert_eq!(
            built.case["porous_blocks"],
            serde_json::json!([{"name": "porous_Brick", "min": [10, 1, 1], "max": [15, 9, 9], "viscous_resistance_per_m2": 1e6, "inertial_resistance_per_m": 50.0}])
        );
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "porous_blocks_v1"));
        input.porous_boxes = vec![("Brick".into(), [[40.0, 4.0, 4.0], [41.0, 36.0, 36.0]])];
        assert!(build(&channel(), &porous, &input).unwrap_err().to_string().contains("thinner than a cell"));
        // A heat exchanger's heat goes into the block's row, and needs heat on.
        porous.porous[0].power_w = Some(40.0);
        assert!(porous.validate().unwrap_err().to_string().contains("needs heat on"));
        porous.heat = Some(ModelHeat::default());
        porous.validate().expect("heat on");
        input.porous_boxes = vec![("Brick".into(), [[40.0, 4.0, 4.0], [60.0, 36.0, 36.0]])];
        let built = build(&channel(), &porous, &input).expect("porous heat");
        assert_eq!(built.case["porous_blocks"][0]["power_w"], 40.0);
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "porous_heat_v1"));
        porous.porous[0].power_w = Some(f64::NAN);
        assert!(porous.validate().is_err(), "heat must be finite");
        porous.porous[0].power_w = None;
        porous.porous[0].viscous_resistance_per_m2 = 0.0;
        porous.porous[0].inertial_resistance_per_m = 0.0;
        assert!(porous.validate().is_err(), "no resistance at all");
    }

    /// The duct with a box `name` from `lo` to `hi` (mm) in its channel, as a second body.
    fn duct_with_box(name: &str, lo: [f64; 3], hi: [f64; 3]) -> ModelInput {
        let mut input = duct();
        add_box(&mut input, name, lo, hi);
        input
    }

    /// A box body `name` added to `input`'s bodies.
    fn add_box(input: &mut ModelInput, name: &str, lo: [f64; 3], hi: [f64; 3]) {
        let offset = input.obj.lines().filter(|l| l.starts_with("v ")).count();
        let mut obj = Obj::default();
        for axis in 0..3 {
            for (side, sign) in [(lo, -1.0), (hi, 1.0)] {
                let (u, v) = ((axis + 1) % 3, (axis + 2) % 3);
                let corner = |a: f64, b: f64| {
                    let mut p = [0.0; 3];
                    p[axis] = side[axis];
                    p[u] = a;
                    p[v] = b;
                    p
                };
                let mut normal = [0.0; 3];
                normal[axis] = sign;
                obj.quad([corner(lo[u], lo[v]), corner(hi[u], lo[v]), corner(hi[u], hi[v]), corner(lo[u], hi[v])], normal);
            }
        }
        let mut text = format!("o {name}\n");
        for p in &obj.points {
            text.push_str(&format!("v {} {} {}\n", p[0], p[1], p[2]));
        }
        for line in obj.faces.lines() {
            let ids: Vec<String> =
                line.split_whitespace().skip(1).filter_map(|i| i.parse::<usize>().ok()).map(|i| (i + offset).to_string()).collect();
            text.push_str(&format!("f {}\n", ids.join(" ")));
        }
        input.obj.push_str(&text);
    }

    /// Ionic wind: the emitter is a lumped wire, the collector a body, the case carries both in
    /// volts and metres and asks for `ionic_wind_v1`; it refuses the graphics card, cut cells and
    /// an electrode that is not in the study.
    #[test]
    fn ionic_wind_goes_into_the_case_with_its_wires_lumped() {
        use crate::ion_wind::{ModelCollector, ModelEmitter, ModelIonWind};
        let inlet = OpeningRole::Inlet { speed_m_per_s: 0.01 };
        let outlet = OpeningRole::Outlet { pressure_m2_per_s2: 0.0 };
        let mut study = link(&[("in", inlet), ("out", outlet)]);
        // The duct's ends are closed: the ions alone drive the air.
        study.openings.clear();
        let ions = ModelIonWind {
            emitters: vec![ModelEmitter { body: "Wire".into(), voltage_kv: 15.0, wire_diameter_mm: 0.1 }],
            collectors: vec![ModelCollector { body: "Plate".into(), voltage_kv: 0.0 }],
            relative_air_density: None,
            surface_factor: Some(0.9),
            grounded_sides: vec!["bottom".into()],
        };
        study.ion_wind = Some(ions.clone());
        study.validate().expect("a valid ionic wind");
        let mut input = duct_with_box("Wire", [40.0, 19.0, 19.0], [60.0, 21.0, 21.0]);
        add_box(&mut input, "Plate", [40.0, 4.0, 4.0], [60.0, 8.0, 36.0]);
        let built = build(&channel(), &study, &input).expect("an ionic wind study");
        let block = &built.case["ion_wind"];
        assert_eq!(block["emitters"][0]["body"], "Wire", "{block}");
        assert_eq!(block["emitters"][0]["voltage_v"], serde_json::json!(15000.0));
        assert!((block["emitters"][0]["wire_diameter_m"].as_f64().unwrap_or(0.0) - 1e-4).abs() < 1e-12);
        assert_eq!(block["collectors"][0]["body"], "Plate");
        assert_eq!(block["surface_factor"], serde_json::json!(0.9));
        assert_eq!(block["grounded_sides"], serde_json::json!(["bottom"]));
        let wire = built.case["bodies"].as_array().into_iter().flatten().find(|b| b["name"] == "Wire").expect("the wire is a body");
        assert_eq!(wire["lumped"], true, "the wire has no cell of its own");
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "ionic_wind_v1"));
        // The time step suits the ions' jet, though no opening gives a speed.
        let step = |ion_wind: Option<ModelIonWind>| {
            let study = ModelLink { flow: Some(ModelFlow::AIR), ion_wind, ..study.clone() };
            build(&channel(), &study, &input).expect("a flow study").case["config"]["dt"].as_f64().unwrap_or(0.0)
        };
        assert!(step(Some(ions.clone())) < 0.1 * step(None));
        // Without the plate in the design the study cannot build.
        let alone = duct_with_box("Wire", [40.0, 19.0, 19.0], [60.0, 21.0, 21.0]);
        assert!(build(&channel(), &study, &alone).is_err());
        for refused in [
            ModelLink { gpu_refine: Some(2), ..study.clone() },
            ModelLink { cut_cells: true, ..study.clone() },
            ModelLink { ion_wind: Some(ModelIonWind { collectors: Vec::new(), ..ions.clone() }), ..study.clone() },
            ModelLink {
                ion_wind: Some(ModelIonWind {
                    emitters: vec![ModelEmitter { body: "Wire".into(), voltage_kv: 15.0, wire_diameter_mm: 0.0 }],
                    ..ions.clone()
                }),
                ..study.clone()
            },
            ModelLink { ion_wind: Some(ModelIonWind { grounded_sides: vec!["up".into()], ..ions.clone() }), ..study.clone() },
        ] {
            assert!(refused.validate().is_err(), "{:?}", refused.ion_wind);
        }
    }

    /// A fan body inside the channel becomes an internal fan over the cells it covers, and its
    /// curve's flow counts for the time step; a body that turns gets a rotating region a cell
    /// clear of the domain's sides, and its time step turns it at most 0.1 rad a step.
    #[test]
    fn fans_and_rotating_regions_go_on_the_cells_their_bodies_cover() {
        let inlet = OpeningRole::Inlet { speed_m_per_s: 0.01 };
        let outlet = OpeningRole::Outlet { pressure_m2_per_s2: 0.0 };
        let mut fan = link(&[("in", inlet), ("out", outlet)]);
        fan.openings.clear();
        fan.flow = Some(ModelFlow {
            kinematic_viscosity_m2_per_s: 1.5e-5,
            density_kg_per_m3: 1.2,
            end_time_s: 1.0,
            converge_tolerance: None,
            time_step_s: None,
        });
        fan.internal_fans = vec![ModelInternalFan {
            name: "blower".into(),
            body: "Rotor".into(),
            direction: "+x".into(),
            curve: vec![[0.0, 1.0], [1e-4, 0.0]],
            rpm: None,
        }];
        for (rpm, valid) in [(Some(2200.0), true), (Some(-900.0), true), (Some(0.0), false), (Some(f64::NAN), false), (Some(1e9), false)] {
            let mut said = fan.clone();
            said.internal_fans[0].rpm = rpm;
            assert_eq!(said.validate().is_ok(), valid, "{rpm:?}");
        }
        let input = duct_with_box("Rotor", [40.0, 12.0, 12.0], [60.0, 28.0, 28.0]);
        let built = build(&channel(), &fan, &input).expect("an internal fan");
        let row = &built.case["internal_fans"][0];
        assert_eq!((row["name"].as_str(), row["direction"].as_str()), (Some("blower"), Some("+x")), "{row}");
        assert_eq!((row["min"].clone(), row["max"].clone()), (serde_json::json!([10, 3, 3]), serde_json::json!([15, 7, 7])));
        assert!(built.case["bodies"].as_array().into_iter().flatten().all(|b| b["name"] != "Rotor"), "the fan's body is fluid");
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "internal_fans_v1"));
        assert!(row.get("rpm").is_none() && !crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "internal_fan_swirl_v1"));
        let mut spun = fan.clone();
        spun.internal_fans[0].rpm = Some(-2200.0);
        let spun = build(&channel(), &spun, &input).expect("a turning fan");
        assert_eq!(spun.case["internal_fans"][0]["rpm"], serde_json::json!(-2200.0), "the case carries the speed");
        assert!(crate::airflow::requirements(&spun.case).iter().any(|r| r.capability == "internal_fan_swirl_v1"));
        crate::airflow::validate(&spun.case).expect("a valid case");
        // 1e-4 m³/s through the domain's narrowest side, 0.1 × 0.04 m: 0.025 m/s, faster than the
        // 0.05 m/s floor only when doubled, so the floor rules; the diffusion limit is larger.
        let dt = built.case["config"]["dt"].as_f64().unwrap_or(0.0);
        assert!(dt > 0.0 && dt <= 0.4 / (2.0 * 0.05 * 750.0) + 1e-12, "{dt}");

        let mut turning = fan.clone();
        turning.internal_fans.clear();
        turning.rotating = vec![ModelRotating {
            name: "spin".into(),
            bodies: vec!["Rotor".into()],
            axis: 0,
            rpm: 600.0,
            margin_cells: 1,
            radii_mm: None,
            turning: false,
        }];
        let built = build(&channel(), &turning, &input).expect("a rotating region");
        let row = &built.case["rotating_regions"][0];
        assert_eq!((row["min"].clone(), row["max"].clone()), (serde_json::json!([9, 2, 2]), serde_json::json!([16, 8, 8])), "{row}");
        assert_eq!(row["axis"], serde_json::json!({"x": 1.0, "y": 0.0, "z": 0.0}));
        let omega = 600.0 * std::f64::consts::TAU / 60.0;
        let dt = built.case["config"]["dt"].as_f64().unwrap_or(0.0);
        assert!((dt - 0.1 / omega).abs() < 1e-12, "{dt}");
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "rotating_regions_v1"));
        assert!(row.get("radii").is_none() && !crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "rotating_rings_v1"));
        // A ring turns only between its radii, in metres in the case, and needs the ring capability.
        turning.rotating[0].radii_mm = Some([4.0, 9.0]);
        let built = build(&channel(), &turning, &input).expect("a rotating ring");
        assert_eq!(built.case["rotating_regions"][0]["radii"], serde_json::json!([0.004, 0.009]));
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "rotating_rings_v1"));
        crate::airflow::validate(&built.case).expect("a valid ring");
        // Moving through the air: the region turns its body through the grid; the run solves the
        // flow alone, with LES and second-order convection, the parts crossing at most half a
        // cell a step, and keeps frames over the last turn for playback.
        turning.rotating[0].turning = true;
        let built = build(&channel(), &turning, &input).expect("parts moving through the air");
        let row = &built.case["rotating_regions"][0];
        assert_eq!((row["motion"].as_str(), row["parts"].clone()), (Some("turning"), serde_json::json!([case_scene::part_name("Rotor")])), "{row}");
        assert!(built.case.get("thermal").is_none() && built.case.get("goal_control").is_none());
        assert_eq!((built.case["turbulence"]["model"].as_str(), built.case["config"]["bounded_convection"].as_bool()), (Some("wale"), Some(true)));
        let narrowest = case_scene::nodes(&built.case)
            .expect("nodes")
            .iter()
            .flat_map(|a| a.windows(2).map(|w| w[1] - w[0]).collect::<Vec<_>>())
            .fold(f64::INFINITY, f64::min);
        let dt = built.case["config"]["dt"].as_f64().unwrap_or(0.0);
        assert!(dt > 0.0 && dt * omega * 0.009 <= 0.5 * narrowest * (1.0 + 1e-9), "{dt}");
        let steps = built.case["output"]["steps"].as_u64().unwrap_or(0);
        let frames = &built.case["motion_frames"];
        let (from, every) = (frames["from_step"].as_u64().unwrap_or(0), frames["every_steps"].as_u64().unwrap_or(0));
        // The frames end on the last step and span at most a turn, 0.1 s at 600 rpm.
        assert!(every > 0 && from >= 1 && (steps - from).is_multiple_of(every), "{frames} of {steps}");
        assert!((steps - from) as f64 * dt <= 0.1 + 1e-9 && steps - from >= every, "{frames} of {steps}");
        for capability in ["turning_parts_v1", "les_v1", "bounded_convection_v1", "motion_frames_v1"] {
            assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == capability), "{capability}");
        }
        crate::airflow::validate(&built.case).expect("a valid case of moving parts");
        // On the graphics card the parts move through the lattice, with the frames for playback.
        turning.gpu_refine = Some(2);
        let built = build(&channel(), &turning, &input).expect("moving parts on the graphics card");
        assert_eq!((built.case["gpu"]["refine"].as_u64(), built.case["rotating_regions"][0]["motion"].as_str()), (Some(2), Some("turning")));
        assert!(built.case.get("motion_frames").is_some() && built.case.get("turbulence").is_none());
        for capability in ["gpu_lattice_flow_v1", "gpu_lattice_turning_v1", "gpu_lattice_motion_v1"] {
            assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == capability), "{capability}");
        }
        crate::airflow::validate(&built.case).expect("a valid case of moving parts on the card");
        turning.gpu_refine = None;
        turning.rotating[0].turning = false;
        // Standing again, a case built from the moving one keeps none of its frames.
        assert!(build(&built.case, &turning, &input).expect("standing again").case.get("motion_frames").is_none());
        for bad in [[9.0, 4.0], [-1.0, 4.0], [0.0, f64::NAN]] {
            turning.rotating[0].radii_mm = Some(bad);
            assert!(turning.validate().is_err(), "{bad:?}");
        }
        turning.rotating[0].radii_mm = None;
        // A region of a body that is not in the study, or of none, is refused.
        turning.rotating[0].bodies.clear();
        assert!(turning.validate().is_err());
    }

    /// The duct's outer underside fills the domain's lowest side: no fluid touches that side,
    /// but heat is solved in the solid cells too, so a temperature condition goes on it.
    #[test]
    fn a_thermal_condition_goes_on_a_side_only_solid_touches() {
        let mut cold = link(&[]);
        cold.heat = Some(ModelHeat {
            face_conditions: vec![FaceThermal {
                name: "cold plate".into(),
                face: FaceRef { body: "Duct".into(), face: "underside".into() },
                condition: ThermalFace::Temperature { temperature_k: 290.0 },
            }],
            ..Default::default()
        });
        let mut input = duct();
        input.faces = vec![ResolvedFace {
            name: "underside".into(),
            body: "Duct".into(),
            plane: Some(([0.0, 0.0, -1.0], [50.0, 20.0, 0.0])),
            ..Default::default()
        }];
        let built = build(&channel(), &cold, &input).expect("a condition on an all-solid side");
        assert_eq!(
            built.case["thermal"]["boundaries"],
            serde_json::json!([{"patch": "front", "condition": {"kind": "temperature", "temperature_k": 290.0}}])
        );
    }

    /// The automatic grid (2 mm, the duct's walls two cells thick: 20 000 cells) split in two
    /// everywhere would be 160 000 cells: its base cells grow until the refinement fits. A
    /// typed cell size is refused instead.
    #[test]
    fn an_automatic_grid_makes_room_for_its_refinements() {
        let mut auto = link(&[]);
        auto.cell_mm = None;
        auto.refinements = vec![Refinement { name: "all".into(), target: RefineTarget::Body { body: "Duct".into() }, factor: 2, margin_cells: 0.0 }];
        let built = build(&channel(), &auto, &duct()).expect("room made");
        let cells: u64 = built.case["mesh"]["dimensions"].as_array().into_iter().flatten().filter_map(Value::as_u64).product();
        assert!(cells <= crate::MAX_CELLS && cells > crate::MAX_CELLS / 4, "{cells}");
        assert!(built.notes.iter().any(|n| n.contains("needed room under the cell limit")), "{:?}", built.notes);
        let mut typed = auto.clone();
        typed.cell_mm = Some(2.0);
        let refused = build(&channel(), &typed, &duct()).expect_err("over the limit");
        assert!(refused.to_string().contains("the local mesh would need"), "{refused}");
    }

    #[test]
    fn goals_read_condition_patches_domain_sides_and_wall_patches_made_for_them() {
        let inlet = OpeningRole::Inlet { speed_m_per_s: 0.5 };
        let mut goals = link(&[("in", inlet)]);
        let face = |name: &str| FaceRef { body: "Duct".into(), face: name.into() };
        goals.openings[0].face = face("left end");
        goals.goals = vec![
            ModelGoal {
                name: "inflow".into(),
                kind: ModelGoalKind::FaceVolumeFlow,
                face: Some(face("left end")),
                point_mm: None,
                expression: None,
                body: None,
            },
            ModelGoal {
                name: "outflow".into(),
                kind: ModelGoalKind::FaceVolumeFlow,
                face: Some(face("right end")),
                point_mm: None,
                expression: None,
                body: None,
            },
            ModelGoal {
                name: "wall_p".into(),
                kind: ModelGoalKind::FaceMeanPressure,
                face: Some(face("inner y")),
                point_mm: None,
                expression: None,
                body: None,
            },
            ModelGoal {
                name: "mid_p".into(),
                kind: ModelGoalKind::PointPressure,
                face: None,
                point_mm: Some([50.0, 20.0, 20.0]),
                expression: None,
                body: None,
            },
            ModelGoal {
                name: "balance".into(),
                kind: ModelGoalKind::Equation,
                face: None,
                point_mm: None,
                expression: Some("inflow + outflow".into()),
                body: None,
            },
        ];
        let mut input = duct();
        let left = ResolvedFace { name: "left end".into(), ..end(0.0, -1.0) };
        let right = ResolvedFace { name: "right end".into(), ..end(100.0, 1.0) };
        let inner =
            ResolvedFace { name: "inner y".into(), plane: Some(([0.0, 1.0, 0.0], [50.0, 4.0, 20.0])), body: "Duct".into(), triangles: vec![12, 13] };
        // In face_refs order: the condition's face, then the goals' faces.
        input.faces = vec![left.clone(), left, right, inner];
        let built = build(&channel(), &goals, &input).expect("goals");
        assert!(built.issues.is_empty(), "{:?}", built.issues);
        let rows = built.case["goals"].as_array().cloned().unwrap_or_default();
        let target = |name: &str| rows.iter().find(|g| g["name"] == name).map(|g| g["target"].clone());
        assert_eq!(target("inflow"), Some(serde_json::json!("left")));
        assert_eq!(target("outflow"), Some(serde_json::json!("right")));
        // A face without a condition gets a wall patch of its own to be measured on.
        assert_eq!(target("wall_p"), Some(serde_json::json!("goal_wall_p")));
        assert_eq!(built.case["face_conditions"][0]["name"], "goal_wall_p");
        let mid = rows.iter().find(|g| g["name"] == "mid_p").cloned().unwrap_or_default();
        assert_eq!(mid["point"], serde_json::json!([0.05, 0.02, 0.02]));
        assert_eq!(rows.iter().find(|g| g["name"] == "balance").map(|g| g["expression"].clone()), Some(serde_json::json!("inflow + outflow")));
        // Goal names must be identifiers an equation can use.
        let mut bad_name = goals.clone();
        bad_name.goals[0].name = "in flow".into();
        assert!(bad_name.validate().is_err());
    }

    #[test]
    fn cut_cells_are_asked_for_and_keep_thin_walls_without_the_staircase_note() {
        // 10 mm cells and 4 mm walls: the staircase loses them, cut cells keep them.
        let mut coarse = link(&[]);
        coarse.cell_mm = Some(10.0);
        coarse.cut_cells = true;
        let built = build(&channel(), &coarse, &duct()).expect("cut");
        assert_eq!(built.case["cut_cells"], serde_json::json!(true));
        // The 4 mm walls read as 3.75 mm on the 1.25 mm sub-lattice: 100 × (40² − 32.5²) of the
        // duct's 100 × (40² − 32²) mm³.
        let expected = (40.0f64 * 40.0 - 32.5 * 32.5) / (40.0 * 40.0 - 32.0 * 32.0);
        assert!((built.solid_fraction - expected).abs() < 1e-9, "{} against {expected}", built.solid_fraction);
        assert!(!built.notes.iter().any(|n| n.contains("walls thinner than a cell")), "{:?}", built.notes);
        // The duct's walls cover the boundary layer of the four side faces of the domain.
        let velocity = |case: &Value, patch: &str| case["velocity_boundaries"].as_array().into_iter().flatten().any(|r| r["patch"] == patch);
        for patch in ["bottom", "top", "front", "back"] {
            assert!(!velocity(&built.case, patch), "{patch}");
        }
        assert!(velocity(&built.case, "left"), "the open ends have fluid at them");
        // Off again: the flag goes.
        coarse.cut_cells = false;
        assert_eq!(build(&built.case, &coarse, &duct()).expect("staircase").case.get("cut_cells"), None);
        // Not with heat transfer yet.
        coarse.cut_cells = true;
        coarse.heat = Some(ModelHeat::default());
        let why = build(&channel(), &coarse, &duct()).expect_err("thermal").to_string();
        assert!(why.contains("cut cells do not work with heat transfer"), "{why}");
    }

    #[test]
    fn a_study_on_the_graphics_card_asks_for_its_lattice_and_its_heat() {
        let mut card = link(&[]);
        card.cell_mm = Some(10.0);
        // On the processor the case has no `gpu` and needs no such solver.
        let built = build(&channel(), &card, &duct()).expect("on the processor");
        assert!(built.case.get("gpu").is_none() && !crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "gpu_lattice_flow_v1"));
        card.gpu_refine = Some(4);
        card.validate().expect("a lattice four times finer");
        let built = build(&channel(), &card, &duct()).expect("on the graphics card");
        assert_eq!(built.case["gpu"], serde_json::json!({"refine": 4}));
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "gpu_lattice_flow_v1"));
        crate::airflow::validate(&built.case).expect("a valid case for the graphics card");
        assert!(built.notes.iter().any(|n| n.contains("on the graphics card")), "{:?}", built.notes);
        // A goal goes to the card and asks for the card's.
        assert!(!crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "gpu_lattice_goals_v1"));
        card.goals =
            vec![ModelGoal { name: "v_max".into(), kind: ModelGoalKind::GlobalMaxSpeed, face: None, point_mm: None, expression: None, body: None }];
        let built = build(&channel(), &card, &duct()).expect("a goal kept");
        assert_eq!(built.case["goals"][0]["kind"], "global_max_speed");
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "gpu_lattice_goals_v1"));
        // Dust goes too, and asks for the card's.
        use crate::environment::{DustEntry, ModelDust, default_sizes};
        card.dust = Some(ModelDust {
            concentration_mg_per_m3: 0.5,
            sizes: default_sizes(),
            density_kg_per_m3: 2000.0,
            particles_per_size: 100,
            entry: DustEntry::Box { low_mm: [0.0, 4.0, 4.0], high_mm: [100.0, 36.0, 36.0] },
            max_time_s: 600.0,
        });
        let built = build(&channel(), &card, &duct()).expect("dust kept");
        assert!(built.case.get("dust").is_some());
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "gpu_lattice_dust_v1"));
        card.dust = None;
        // Heat goes with the flow to the card and asks for the card's heat.
        card.heat = Some(ModelHeat::default());
        let built = build(&channel(), &card, &duct()).expect("heat kept");
        assert!(built.case.get("thermal").is_some());
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "gpu_lattice_heat_v1"));
        // Heat that drives the flow goes too, and asks for that of the card.
        card.heat = Some(ModelHeat { buoyancy: Some(ModelBuoyancy::AIR), ..ModelHeat::default() });
        let built = build(&channel(), &card, &duct()).expect("buoyancy kept");
        assert!(built.case.pointer("/thermal/buoyancy").is_some());
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "gpu_lattice_buoyancy_v1"));
        card.heat = None;
        // Back on the processor, a case built from the card's no longer asks for the card.
        let mut processor = card.clone();
        processor.gpu_refine = None;
        assert!(build(&built.case, &processor, &duct()).expect("back on the processor").case.get("gpu").is_none());
        // A locally refined grid goes too: the lattice is as fine everywhere as its smallest
        // cell, the build says how many cells that is, and the case asks for a solver that
        // takes such a grid on the card.
        card.refinements = vec![Refinement {
            name: "near".into(),
            target: RefineTarget::Region { low_mm: [20.0, 10.0, 10.0], high_mm: [40.0, 30.0, 30.0] },
            factor: 2,
            margin_cells: 0.0,
        }];
        let built = build(&channel(), &card, &duct()).expect("a locally refined grid on the card");
        assert!(built.case.pointer("/mesh/coordinates").is_some_and(|c| !c.is_null()));
        assert!(crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "gpu_lattice_local_mesh_v1"));
        assert!(built.notes.iter().any(|n| n.contains("as fine everywhere as the grid's smallest cell")), "{:?}", built.notes);
        card.refinements.clear();
        let built = build(&channel(), &card, &duct()).expect("an even grid again");
        assert!(!crate::airflow::requirements(&built.case).iter().any(|r| r.capability == "gpu_lattice_local_mesh_v1"));
        // The lattice is 1 to 16 times finer.
        // Cut cells go to the card, with the heat they do not go with on the processor, and
        // ask for the card's.
        card.cut_cells = true;
        card.heat = Some(ModelHeat::default());
        card.validate().expect("cut cells on the card");
        let built = build(&channel(), &card, &duct()).expect("cut cells kept");
        assert!(built.case["cut_cells"] == true && built.case.get("thermal").is_some());
        card.cut_cells = false;
        card.heat = None;
        for refine in [0, 17] {
            card.gpu_refine = Some(refine);
            assert!(card.validate().is_err(), "{refine}");
        }
        assert!(crate::airflow::validate(&serde_json::json!({"solver": "collocated_flow3d", "gpu": {"refine": 17}})).is_err());
    }

    #[test]
    fn coarse_cells_lose_thin_walls_and_say_so() {
        let mut coarse = link(&[]);
        coarse.cell_mm = Some(10.0);
        let built = build(&channel(), &coarse, &duct()).expect("build");
        assert!(built.notes.iter().any(|n| n.contains("walls thinner than a cell")), "{:?}", built.notes);
    }
}
