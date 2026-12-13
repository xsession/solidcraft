//! Solvers on a graphics card (feature `gpu`), through wgpu on Vulkan.
//!
//! [`open`] picks the card: the one named by `CFD_SOLVE_GPU` (part of its name, any case) or by
//! the case (or `#` and its number in [`cards`]), else a discrete card before an integrated one, and of those the one with the most
//! memory it lets a buffer use. [`lattice`] runs lattice Boltzmann flow on it, [`maxwell`]
//! electromagnetic waves in a box, [`acoustic`] sound in two dimensions.
pub mod acoustic;
pub mod lattice;
pub mod maxwell;

use crate::{Result, SolverError};

/// An open graphics card.
pub struct Device {
    pub device: wgpu::Device,
    pub queue: wgpu::Queue,
    /// The card's name, as its driver gives it.
    pub name: String,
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
    /// `discrete`, `integrated`, `virtual` or `other`.
    pub kind: &'static str,
    /// The largest buffer its driver allows, bytes: a bound on the grid, not its free memory.
    pub max_buffer_bytes: u64,
}

fn kind(adapter: &wgpu::Adapter) -> &'static str {
    match adapter.get_info().device_type {
        wgpu::DeviceType::DiscreteGpu => "discrete",
        wgpu::DeviceType::IntegratedGpu => "integrated",
        wgpu::DeviceType::VirtualGpu => "virtual",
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

/// Open the card to run on. `wanted` is part of a card's name, or `#` and its number in
/// [`cards`]; `CFD_SOLVE_GPU` overrides it.
pub fn open(wanted: Option<&str>) -> Result<Device> {
    let adapters = adapters();
    let wanted = std::env::var("CFD_SOLVE_GPU").ok().filter(|w| !w.trim().is_empty()).or(wanted.map(str::to_owned));
    let names: Vec<String> = adapters.iter().map(|a| a.get_info().name).collect();
    let rank = |a: &wgpu::Adapter| {
        let kind = match kind(a) {
            "discrete" => 3,
            "integrated" => 2,
            "virtual" => 1,
            _ => 0,
        };
        (kind, a.limits().max_buffer_size)
    };
    let mut candidates = adapters.iter().filter(|a| usable(a));
    let chosen = match &wanted {
        Some(w) => match card_number(w) {
            Some(index) => candidates.nth(index),
            None => {
                let w = w.to_lowercase();
                candidates.find(|a| a.get_info().name.to_lowercase().contains(&w))
            }
        },
        // The last of equals: a second card is usually the one added for computing.
        None => candidates.max_by_key(|a| rank(a)),
    };
    let adapter = chosen.ok_or_else(|| {
        failure(match &wanted {
            Some(w) => format!("no Vulkan card like {w:?} with {STORAGE_BUFFERS} storage buffers per shader; found {names:?}"),
            None => format!("no Vulkan card with {STORAGE_BUFFERS} storage buffers per shader; found {names:?}"),
        })
    })?;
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
    Ok(Device { device, queue, name: adapter.get_info().name, limits })
}

#[cfg(test)]
mod tests {
    use super::card_number;

    #[test]
    fn a_card_is_named_by_number_or_by_part_of_its_name() {
        assert_eq!(card_number("#0"), Some(0));
        assert_eq!(card_number(" #12 "), Some(12));
        assert_eq!(card_number("V100"), None);
        assert_eq!(card_number("#V100"), None);
    }
}
