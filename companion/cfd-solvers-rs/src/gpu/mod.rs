//! Solvers on a graphics card (feature `gpu`), through wgpu on Vulkan.
//!
//! [`open`] picks the card: the one named by `CFD_SOLVE_GPU` (part of its name, any case) or by
//! the case, else a discrete card before an integrated one, and of those the one with the most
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

/// Open the card to run on. `wanted` is part of a card's name; `CFD_SOLVE_GPU` overrides it.
pub fn open(wanted: Option<&str>) -> Result<Device> {
    let instance =
        wgpu::Instance::new(wgpu::InstanceDescriptor { backends: wgpu::Backends::VULKAN, ..wgpu::InstanceDescriptor::new_without_display_handle() });
    let adapters = pollster::block_on(instance.enumerate_adapters(wgpu::Backends::VULKAN));
    let wanted = std::env::var("CFD_SOLVE_GPU").ok().filter(|w| !w.trim().is_empty()).or(wanted.map(str::to_owned));
    let names: Vec<String> = adapters.iter().map(|a| a.get_info().name).collect();
    let rank = |a: &wgpu::Adapter| {
        let kind = match a.get_info().device_type {
            wgpu::DeviceType::DiscreteGpu => 3,
            wgpu::DeviceType::IntegratedGpu => 2,
            wgpu::DeviceType::VirtualGpu => 1,
            _ => 0,
        };
        (kind, a.limits().max_buffer_size)
    };
    let usable = |a: &&wgpu::Adapter| a.limits().max_storage_buffers_per_shader_stage >= STORAGE_BUFFERS;
    let chosen = match &wanted {
        Some(w) => {
            let w = w.to_lowercase();
            adapters.iter().filter(usable).find(|a| a.get_info().name.to_lowercase().contains(&w))
        }
        // The last of equals: a second card is usually the one added for computing.
        None => adapters.iter().filter(usable).max_by_key(|a| rank(a)),
    };
    let adapter = chosen.ok_or_else(|| {
        failure(match &wanted {
            Some(w) => format!("no Vulkan card named like {w:?} with {STORAGE_BUFFERS} storage buffers per shader; found {names:?}"),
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
