//! Solvers on a graphics card (feature `gpu`), through wgpu on Vulkan.
//!
//! [`open`] picks the card: the one named by `CFD_SOLVE_GPU` (part of its name, any case) or by
//! the case (or `#` and its number in [`cards`]), else a discrete card before an integrated one, and of those the one with the most
//! memory it lets a buffer use. [`open_all`] opens several, over which [`split`] shares one
//! lattice. [`lattice`] runs lattice Boltzmann flow on it, [`maxwell`]
//! electromagnetic waves in a box, [`acoustic`] sound in two dimensions.
pub mod acoustic;
pub mod aero;
pub mod lattice;
pub mod maxwell;
pub mod split;

use crate::{Result, SolverError};

/// An open graphics card.
pub struct Device {
    pub device: wgpu::Device,
    pub queue: wgpu::Queue,
    /// The card's name, as its driver gives it.
    pub name: String,
    /// As [`Card::kind`].
    pub kind: &'static str,
    pub limits: wgpu::Limits,
}

fn failure(what: impl std::fmt::Display) -> SolverError {
    SolverError::NumericalFailure(format!("graphics card: {what}"))
}

/// The storage buffers one lattice dispatch binds.
const STORAGE_BUFFERS: u32 = 16;

/// A graphics card the solvers can run on.
#[derive(Clone, Debug, PartialEq, serde::Serialize)]
pub struct Card {
    /// Its place in the list, for `CFD_SOLVE_GPU=#1`.
    pub index: usize,
    pub name: String,
    /// `discrete`, `integrated`, `virtual`, `processor` (Vulkan on the processor) or `other`.
    pub kind: &'static str,
    /// The largest buffer its driver allows, bytes: a bound on the grid, not its free memory.
    pub max_buffer_bytes: u64,
}

fn kind(adapter: &wgpu::Adapter) -> &'static str {
    match adapter.get_info().device_type {
        wgpu::DeviceType::DiscreteGpu => "discrete",
        wgpu::DeviceType::IntegratedGpu => "integrated",
        wgpu::DeviceType::VirtualGpu => "virtual",
        wgpu::DeviceType::Cpu => "processor",
        _ => "other",
    }
}

/// Every Vulkan adapter, in the driver's order.
fn adapters() -> Vec<wgpu::Adapter> {
    let instance =
        wgpu::Instance::new(wgpu::InstanceDescriptor { backends: wgpu::Backends::VULKAN, ..wgpu::InstanceDescriptor::new_without_display_handle() });
    pollster::block_on(instance.enumerate_adapters(wgpu::Backends::VULKAN))
}

fn usable(adapter: &wgpu::Adapter) -> bool {
    adapter.limits().max_storage_buffers_per_shader_stage >= STORAGE_BUFFERS
}

/// The cards the solvers can run on. Their order is the driver's, the same from run to run.
pub fn cards() -> Vec<Card> {
    adapters()
        .iter()
        .filter(|a| usable(a))
        .enumerate()
        .map(|(index, a)| Card { index, name: a.get_info().name, kind: kind(a), max_buffer_bytes: a.limits().max_buffer_size })
        .collect()
}

/// `#2` names the third of [`cards`], which tells two cards of one model apart.
fn card_number(wanted: &str) -> Option<usize> {
    wanted.trim().strip_prefix('#')?.parse().ok()
}

fn rank(a: &wgpu::Adapter) -> (u8, u64) {
    let kind = match kind(a) {
        "discrete" => 3,
        "integrated" => 2,
        "virtual" => 1,
        _ => 0,
    };
    (kind, a.limits().max_buffer_size)
}

/// `CFD_SOLVE_GPU`, unless empty.
fn environment() -> Option<String> {
    std::env::var("CFD_SOLVE_GPU").ok().filter(|w| !w.trim().is_empty())
}

/// The cards a list like `V100, #0` names, or every card for `all`; none when it names one.
fn several(wanted: &str) -> Option<Vec<&str>> {
    let list: Vec<&str> = wanted.split(',').map(str::trim).filter(|w| !w.is_empty()).collect();
    (list.len() > 1 || list.iter().any(|w| w.eq_ignore_ascii_case("all"))).then_some(list)
}

/// The adapter `wanted` names, by its number among the usable ones or by part of its name.
fn find<'a>(adapters: &'a [wgpu::Adapter], wanted: &str) -> Option<&'a wgpu::Adapter> {
    let mut usable = adapters.iter().filter(|a| usable(a));
    match card_number(wanted) {
        Some(index) => usable.nth(index),
        None => {
            let wanted = wanted.trim().to_lowercase();
            usable.find(|a| a.get_info().name.to_lowercase().contains(&wanted))
        }
    }
}

fn missing(adapters: &[wgpu::Adapter], wanted: Option<&str>) -> SolverError {
    let names: Vec<String> = adapters.iter().map(|a| a.get_info().name).collect();
    failure(match wanted {
        Some(w) => format!("no Vulkan card like {w:?} with {STORAGE_BUFFERS} storage buffers per shader; found {names:?}"),
        None => format!("no Vulkan card with {STORAGE_BUFFERS} storage buffers per shader; found {names:?}"),
    })
}

/// Open the cards to share a run between: those `CFD_SOLVE_GPU` names (a list with commas, or
/// `all` the graphics cards), else those of `devices`, else the one [`open`] picks by `device`. A card named twice
/// is opened twice.
pub fn open_all(device: Option<&str>, devices: &[String]) -> Result<Vec<Device>> {
    let wanted = match environment() {
        Some(w) => several(&w).is_some().then_some(w),
        None => (!devices.is_empty()).then(|| devices.join(",")),
    };
    let Some(wanted) = wanted else {
        return Ok(vec![open(device)?]);
    };
    let adapters = adapters();
    let names = several(&wanted).unwrap_or_else(|| vec![wanted.trim()]);
    let chosen: Vec<&wgpu::Adapter> = if names.iter().any(|w| w.eq_ignore_ascii_case("all")) {
        // Not the processor posing as a card: the solver's own threads need it, and it adds a
        // hundredth of a card's speed. It runs when it is named.
        adapters.iter().filter(|a| usable(a) && kind(a) != "processor").collect()
    } else {
        names.iter().map(|w| find(&adapters, w).ok_or_else(|| missing(&adapters, Some(w)))).collect::<Result<_>>()?
    };
    if chosen.is_empty() {
        return Err(missing(&adapters, None));
    }
    chosen.into_iter().map(connect).collect()
}

/// Open the card to run on. `wanted` is part of a card's name, or `#` and its number in
/// [`cards`]; `CFD_SOLVE_GPU` overrides it. Of several it names, the best.
pub fn open(wanted: Option<&str>) -> Result<Device> {
    let adapters = adapters();
    let wanted = environment().or(wanted.map(str::to_owned));
    let chosen = match &wanted {
        Some(w) => match several(w) {
            Some(names) if names.iter().any(|n| n.eq_ignore_ascii_case("all")) => adapters.iter().filter(|a| usable(a)).max_by_key(|a| rank(a)),
            Some(names) => names.iter().filter_map(|n| find(&adapters, n)).max_by_key(|a| rank(a)),
            None => find(&adapters, w),
        },
        // The last of equals: a second card is usually the one added for computing.
        None => adapters.iter().filter(|a| usable(a)).max_by_key(|a| rank(a)),
    };
    connect(chosen.ok_or_else(|| missing(&adapters, wanted.as_deref()))?)
}

/// Open the card of this number in [`cards`], whatever the environment says.
pub fn open_number(index: usize) -> Result<Device> {
    let adapters = adapters();
    let wanted = format!("#{index}");
    connect(find(&adapters, &wanted).ok_or_else(|| missing(&adapters, Some(&wanted)))?)
}

fn connect(adapter: &wgpu::Adapter) -> Result<Device> {
    let supported = adapter.limits();
    let mut limits = wgpu::Limits::downlevel_defaults().using_resolution(supported.clone());
    limits.max_storage_buffers_per_shader_stage = STORAGE_BUFFERS;
    limits.max_storage_buffer_binding_size = supported.max_storage_buffer_binding_size;
    limits.max_buffer_size = supported.max_buffer_size;
    limits.max_compute_workgroups_per_dimension = supported.max_compute_workgroups_per_dimension;
    limits.max_compute_invocations_per_workgroup = supported.max_compute_invocations_per_workgroup.min(256);
    limits.max_compute_workgroup_size_x = supported.max_compute_workgroup_size_x.min(256);
    limits.max_compute_workgroup_storage_size = supported.max_compute_workgroup_storage_size.min(16384);
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
        label: Some("cfd-solve"),
        required_limits: limits.clone(),
        ..Default::default()
    }))
    .map_err(failure)?;
    Ok(Device { device, queue, name: adapter.get_info().name, kind: kind(adapter), limits })
}

#[cfg(test)]
mod tests {
    use super::{card_number, several};

    #[test]
    fn several_cards_are_named_by_a_list_or_all() {
        assert_eq!(several("V100, #0"), Some(vec!["V100", "#0"]));
        assert_eq!(several(" All "), Some(vec!["All"]));
        assert_eq!(several("V100"), None);
        assert_eq!(several("V100,"), None);
    }

    #[test]
    fn a_card_is_named_by_number_or_by_part_of_its_name() {
        assert_eq!(card_number("#0"), Some(0));
        assert_eq!(card_number(" #12 "), Some(12));
        assert_eq!(card_number("V100"), None);
        assert_eq!(card_number("#V100"), None);
    }
}
