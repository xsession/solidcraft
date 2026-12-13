//! One lattice over several graphics cards: each computes a slab of layers along z and passes its
//! edge layers to its neighbours every step. Each card's share follows its speed on this very
//! lattice, measured first on a piece of it and then all through the run, so a card that slows
//! down hands layers on, and a card too slow to help is left out.
use super::{
    failure,
    lattice::{bytes_for, FanGpu, Lattice, Link, Setup, INLETS, NEIGHBOUR_LOST},
    Device,
};
use crate::{require, Result};

/// Fewest layers a card computes: its two edges.
const FEWEST: usize = 2;
/// A further card must shorten a step by this share of it, and a move of layers by `MOVE`.
const WORTH: f64 = 0.02;
const MOVE: f64 = 0.05;
/// How long the cards are timed before their shares are looked at again, s.
const LOOK_S: f64 = 1.0;
/// One step in this many is timed, which costs the overlap of that step and its exchange.
const TIMED: usize = 16;
/// Cells and time of the piece a card is first timed on.
const TRIAL_CELLS: usize = 1 << 19;
const TRIAL_S: f64 = 0.1;

/// One card's part in a run.
#[derive(Clone, Debug, serde::Serialize)]
pub struct Share {
    pub device: String,
    /// Layers it computes at the end; 0 for a card left out.
    pub layers: usize,
    pub cells: usize,
    /// Its speed when last timed.
    pub million_cell_updates_per_s: f64,
}

struct Card {
    gpu: Device,
    /// Layers it computes in a second, as last timed.
    speed: f64,
    /// The most layers it may hold.
    most: usize,
    part: Option<Lattice>,
    /// Seconds the card worked in the timed steps, and how many those were.
    worked: (f64, usize),
}

/// A lattice on one card, or split over several.
pub struct Split {
    /// In the order of their slabs along z; those left out hold none.
    cards: Vec<Card>,
    layer: usize,
    layers: usize,
    /// Steps and seconds since the shares were last looked at.
    steps: usize,
    wall: f64,
    /// Times layers moved between the cards.
    pub moves: usize,
}

/// How many layers each card gets so that all finish a step together, and the seconds that
/// takes. `speeds` are in layers per second, `most` the layers each may compute, `exchange` the
/// seconds each further card adds to a step. Cards are taken fastest first, as long as
/// each makes the step worthwhile shorter. None where they cannot hold the lattice.
fn plan(speeds: &[f64], most: &[usize], layers: usize, exchange: f64) -> Option<(Vec<usize>, f64)> {
    let mut order: Vec<usize> = (0..speeds.len()).filter(|i| speeds[*i] > 0.0).collect();
    order.sort_by(|a, b| speeds[*b].total_cmp(&speeds[*a]));
    let mut best: Option<(Vec<usize>, f64)> = None;
    for count in 1..=order.len() {
        let Some(given) = share(&order[..count], speeds, most, layers) else { continue };
        let slowest = order[..count].iter().map(|i| given[*i] as f64 / speeds[*i]).fold(0.0, f64::max);
        let time = slowest + exchange * (count - 1) as f64;
        if best.as_ref().is_none_or(|(_, t)| time < (1.0 - WORTH) * t) {
            best = Some((given, time));
        }
    }
    best
}

/// Layers for the cards `chosen`, in proportion to their speed as far as each has room.
fn share(chosen: &[usize], speeds: &[f64], most: &[usize], layers: usize) -> Option<Vec<usize>> {
    let room: usize = chosen.iter().map(|i| most[*i].min(layers)).sum();
    let fewest = if chosen.len() > 1 { FEWEST } else { 1 };
    if room < layers || layers < fewest * chosen.len() || chosen.iter().any(|i| most[*i] < fewest) {
        return None;
    }
    let mut given = vec![0; speeds.len()];
    for i in chosen {
        given[*i] = fewest;
    }
    // The share of each, with the cards that are full passing on what they cannot take.
    let mut open: Vec<usize> = chosen.to_vec();
    let mut left = layers as f64;
    loop {
        let total: f64 = open.iter().map(|i| speeds[*i]).sum();
        let full = open.iter().position(|i| left * speeds[*i] / total > most[*i] as f64);
        let Some(at) = full else {
            for i in &open {
                given[*i] = ((left * speeds[*i] / total) as usize).clamp(fewest, most[*i]);
            }
            break;
        };
        let i = open.swap_remove(at);
        given[i] = most[i];
        left -= most[i] as f64;
    }
    // Rounding: one layer at a time, to the card that has it done first or from the last to finish.
    let time = |given: &[usize], i: usize, more: usize| (given[i] + more) as f64 / speeds[i];
    while given.iter().sum::<usize>() < layers {
        let i = *chosen.iter().filter(|i| given[**i] < most[**i]).min_by(|a, b| time(&given, **a, 1).total_cmp(&time(&given, **b, 1)))?;
        given[i] += 1;
    }
    while given.iter().sum::<usize>() > layers {
        let i = *chosen.iter().filter(|i| given[**i] > fewest).max_by(|a, b| time(&given, **a, 0).total_cmp(&time(&given, **b, 0)))?;
        given[i] -= 1;
    }
    Some(given)
}

/// The memory a card without its own may take of the machine's, bytes: a quarter of what is free.
fn borrowed() -> u64 {
    let lines = std::fs::read_to_string("/proc/meminfo").unwrap_or_default();
    let kb = lines.lines().find_map(|l| l.strip_prefix("MemAvailable:")?.trim().strip_suffix("kB")?.trim().parse::<u64>().ok());
    kb.map_or(1 << 30, |kb| kb * 1024 / 4)
}

/// Layers per second of a card on a piece from the middle of the lattice.
fn trial(gpu: &Device, setup: &Setup) -> Result<f64> {
    let [nx, ny, nz] = setup.size;
    let layers = (TRIAL_CELLS / (nx * ny).max(1)).clamp(FEWEST.min(nz), nz);
    let first = (nz - layers) / 2;
    let mut piece = Lattice::slab(gpu, setup, first..first + layers, (layers + 2).min(nz))?;
    // The first steps wait for the driver.
    piece.advance(2)?;
    let mut steps = 1;
    loop {
        let begun = std::time::Instant::now();
        piece.advance(steps)?;
        let took = begun.elapsed().as_secs_f64();
        if took >= TRIAL_S || steps >= 1 << 12 {
            return Ok((layers * steps) as f64 / took.max(1e-9));
        }
        steps *= 2;
    }
}

/// A card's speed by solver, for choosing between cards: million cells a second of airflow and
/// of sound, on small grids of their own. A case type compares only with itself.
pub fn speeds(gpu: &Device) -> std::collections::BTreeMap<&'static str, f64> {
    let mut speeds = std::collections::BTreeMap::new();
    let size = [128, 128, 32];
    let setup = Setup {
        size,
        info: vec![super::lattice::FLUID; size.iter().product()],
        tau: 0.6,
        smagorinsky: 0.16,
        pressure_density: 1.0,
        gravity: [0.0; 3],
        sides: [0; 6],
        fans: Vec::new(),
        porous: Vec::new(),
        regions: Vec::new(),
        inlets: [[0.0; 4]; INLETS],
        probes: Vec::new(),
        grid: None,
        grid_planes: Vec::new(),
    };
    if let Ok(layers) = trial(gpu, &setup) {
        speeds.insert("collocated_flow3d", layers * (size[0] * size[1]) as f64 / 1e6);
    }
    let (n, steps) = (512, 24);
    let setup = super::acoustic::Setup {
        size: [n, n],
        spacing: [1e-3; 2],
        dt: 1e-7,
        sound_speed: 343.0,
        reference_sound_speed: 343.0,
        density: 1.2,
        damping_x: vec![1.0; n],
        damping_y: vec![1.0; n],
        velocity: vec![[0.0; 2]; n * n],
        parts: vec![[0.0; 2]; n * n],
        sensors: Vec::new(),
        steps,
    };
    // The first run waits for the driver.
    let timed = || {
        let begun = std::time::Instant::now();
        super::acoustic::run(gpu, &setup).ok().map(|_| begun.elapsed().as_secs_f64())
    };
    if let Some(seconds) = timed().and_then(|_| timed()) {
        speeds.insert("acoustic_kspace2d", (n * n * steps) as f64 / 1e6 / seconds.max(1e-9));
    }
    speeds
}

impl Split {
    pub fn new(gpus: Vec<Device>, setup: &Setup) -> Result<Self> {
        let [nx, ny, layers] = setup.size;
        let layer = nx * ny;
        require(layer > 0 && layers > 0, "a lattice needs cells")?;
        let alone = gpus.len() == 1;
        let mut cards = Vec::new();
        for gpu in gpus {
            if alone {
                let part = Lattice::new(&gpu, setup)?;
                cards.push(Card { gpu, speed: 0.0, most: layers, part: Some(part), worked: (0.0, 0) });
                continue;
            }
            let limit = gpu.limits.max_storage_buffer_binding_size.min(gpu.limits.max_buffer_size);
            let mut most = (limit / (20 * layer as u64)) as usize;
            if gpu.kind != "discrete" {
                most = most.min((borrowed() / bytes_for(layer)) as usize);
            }
            // A card that cannot run a piece of the lattice has no part in it.
            let speed = trial(&gpu, setup).unwrap_or(0.0);
            cards.push(Card { gpu, speed, most: most.min(layers), part: None, worked: (0.0, 0) });
        }
        // The fastest at the end of the row, with one neighbour to exchange with, and each next one
        // beside it; a slower card has the time for two.
        cards.sort_by(|a: &Card, b: &Card| b.speed.total_cmp(&a.speed));
        let mut split = Self { cards, layer, layers, steps: 0, wall: 0.0, moves: 0 };
        if !alone {
            split.begin(setup)?;
        }
        Ok(split)
    }

    /// Share the lattice out and put each part on its card; a card that turns out to have less
    /// memory gets less, and the others more.
    fn begin(&mut self, setup: &Setup) -> Result<()> {
        // Until it is measured: the exchange runs beside the cards' work, but for its waits.
        let exchange = 2e-4;
        loop {
            let speeds: Vec<f64> = self.cards.iter().map(|c| c.speed).collect();
            // A slab also holds the layer beyond each of its ends.
            let most: Vec<usize> = self.cards.iter().map(|c| if c.most >= self.layers { c.most } else { c.most.saturating_sub(2) }).collect();
            let (given, _) = plan(&speeds, &most, self.layers, exchange)
                .ok_or_else(|| failure(format!("the cards together cannot hold {} lattice cells: use fewer cells", self.layer * self.layers)))?;
            let fastest = (0..speeds.len()).max_by(|a, b| speeds[*a].total_cmp(&speeds[*b])).unwrap_or(0);
            let mut first = 0;
            let mut short = false;
            for (i, (card, count)) in self.cards.iter_mut().zip(&given).enumerate() {
                card.part = None;
                let _ = card.gpu.device.poll(wgpu::PollType::wait_indefinitely());
                if *count == 0 || short {
                    continue;
                }
                let own = first..first + count;
                first = own.end;
                let needed = (count + 2).min(self.layers);
                // Room to take layers on later; on the fastest card for all, should the others
                // turn out not to be worth their exchange.
                let wanted = if i == fastest { self.layers } else { needed + count / 3 };
                let mut room = wanted.min(card.most).max(needed);
                loop {
                    match Lattice::slab(&card.gpu, setup, own.clone(), room) {
                        Ok(part) => {
                            card.part = Some(part);
                            break;
                        }
                        Err(_) if room > needed => room = (room * 4 / 5).max(needed),
                        Err(_) => {
                            card.most = needed * 4 / 5;
                            short = true;
                            break;
                        }
                    }
                }
            }
            if !short {
                return Ok(());
            }
        }
    }

    fn parts(&self) -> impl Iterator<Item = &Lattice> {
        self.cards.iter().filter_map(|c| c.part.as_ref())
    }

    pub fn cells(&self) -> usize {
        self.layer * self.layers
    }

    /// The cards' names, those with a part in the run.
    pub fn name(&self) -> String {
        self.cards.iter().filter(|c| c.part.is_some()).map(|c| c.gpu.name.as_str()).collect::<Vec<_>>().join(" + ")
    }

    pub fn shares(&self) -> Vec<Share> {
        let share = |c: &Card| {
            let layers = c.part.as_ref().map_or(0, |p| p.own().len());
            Share { device: c.gpu.name.clone(), layers, cells: layers * self.layer, million_cell_updates_per_s: c.speed * self.layer as f64 / 1e6 }
        };
        self.cards.iter().map(share).collect()
    }

    pub fn set_fans(&self, fans: &[FanGpu]) {
        self.parts().for_each(|p| p.set_fans(fans));
    }

    pub fn set_inlets(&self, inlets: &[[f32; 4]; INLETS]) {
        self.parts().for_each(|p| p.set_inlets(inlets));
    }

    pub fn set_acceleration(&self, cells: &[[f32; 4]]) -> Result<()> {
        self.parts().try_for_each(|p| p.set_acceleration(cells))
    }

    /// Each probe's sum and the count of fluid cells it summed.
    pub fn probe(&self) -> Result<Vec<[f32; 4]>> {
        let mut sums: Vec<[f32; 4]> = Vec::new();
        for part in self.parts() {
            let mine = part.probe()?;
            if sums.is_empty() {
                sums = mine;
            } else {
                for (sum, more) in sums.iter_mut().zip(mine) {
                    for (a, b) in sum.iter_mut().zip(more) {
                        *a += b;
                    }
                }
            }
        }
        Ok(sums)
    }

    /// Each cell's density and velocity (lattice), solids as density 1 at rest.
    pub fn moments(&self) -> Result<Vec<[f32; 4]>> {
        let mut all = Vec::new();
        for part in self.parts() {
            let mine = part.moments()?;
            if all.is_empty() {
                all = mine;
                all.reserve_exact(self.cells().saturating_sub(all.len()));
            } else {
                all.extend_from_slice(&mine);
            }
        }
        Ok(all)
    }

    pub fn advance(&mut self, steps: usize) -> Result<()> {
        if self.parts().count() < 2 {
            return self.cards.iter_mut().filter_map(|c| c.part.as_mut()).try_for_each(|p| p.advance(steps));
        }
        let begun = std::time::Instant::now();
        let before = self.steps;
        let mut parts: Vec<(&mut Lattice, &mut (f64, usize))> =
            self.cards.iter_mut().filter_map(|c| Some((c.part.as_mut()?, &mut c.worked))).collect();
        // Between each two slabs a way up and a way down.
        let mut links: Vec<(Option<Link>, Option<Link>)> = parts.iter().map(|_| (None, None)).collect();
        for lower in 1..links.len() {
            let ((up, above), (down, below)) = (std::sync::mpsc::channel(), std::sync::mpsc::channel());
            if let Some(link) = links.get_mut(lower - 1) {
                link.1 = Some(Link { to: up, from: below });
            }
            if let Some(link) = links.get_mut(lower) {
                link.0 = Some(Link { to: down, from: above });
            }
        }
        let outcomes: Vec<Result<()>> = std::thread::scope(|scope| {
            let threads: Vec<_> = parts
                .iter_mut()
                .zip(links)
                .map(|((part, worked), (below, above))| {
                    scope.spawn(move || -> Result<()> {
                        for step in before..before + steps {
                            if let Some(seconds) = part.step_beside(below.as_ref(), above.as_ref(), step % TIMED == 0)? {
                                worked.0 += seconds;
                                worked.1 += 1;
                            }
                        }
                        part.settle()
                    })
                })
                .collect();
            threads.into_iter().map(|t| t.join().unwrap_or_else(|_| Err(failure("a card's thread stopped")))).collect()
        });
        // A card that failed stops its neighbours: its own error is the one to tell.
        let mut lost = None;
        for error in outcomes.into_iter().filter_map(std::result::Result::err) {
            if !error.to_string().contains(NEIGHBOUR_LOST) {
                return Err(error);
            }
            lost = Some(error);
        }
        if let Some(error) = lost {
            return Err(error);
        }
        self.steps += steps;
        self.wall += begun.elapsed().as_secs_f64();
        if self.wall >= LOOK_S && self.steps >= 2 * TIMED {
            self.balance()?;
        }
        Ok(())
    }

    /// Look at what each card took for its layers, and move layers if that pays.
    fn balance(&mut self) -> Result<()> {
        let now = self.wall / self.steps as f64;
        let (mut slowest, mut links) = (0.0f64, 0usize);
        for card in &mut self.cards {
            let (worked, times) = std::mem::take(&mut card.worked);
            if let Some(part) = card.part.as_ref().filter(|_| times > 0 && worked > 0.0) {
                let step = worked / times as f64;
                slowest = slowest.max(step);
                links += 1;
                card.speed = part.own().len() as f64 / step;
            }
        }
        // What the step takes beyond its slowest card, for each card after the first.
        let exchange = (now - slowest).max(0.0) / links.saturating_sub(1).max(1) as f64;
        (self.steps, self.wall) = (0, 0.0);
        // Only cards already in the run, in the room they have.
        let speeds: Vec<f64> = self.cards.iter().map(|c| if c.part.is_some() { c.speed } else { 0.0 }).collect();
        let most: Vec<usize> =
            self.cards.iter().map(|c| c.part.as_ref().map_or(0, |p| if p.room() >= self.layers { self.layers } else { p.room() - 2 })).collect();
        match plan(&speeds, &most, self.layers, exchange) {
            Some((given, time)) if time < (1.0 - MOVE) * now => self.give(&given),
            _ => Ok(()),
        }
    }

    /// Move layers between the cards so that each computes as many as `given`.
    fn give(&mut self, given: &[usize]) -> Result<()> {
        let mut first = 0;
        let mut wanted = Vec::new();
        for (i, (card, count)) in self.cards.iter_mut().zip(given).enumerate() {
            let own = first..first + count;
            first = own.end;
            if let Some(part) = card.part.as_mut().filter(|_| *count > 0) {
                wanted.extend(part.begin_move(own)?.into_iter().map(|z| (i, z)));
            }
        }
        for (to, z) in wanted {
            let owner = self.parts().find(|p| p.own().contains(&z)).ok_or_else(|| failure("a layer of the lattice is on no card"))?;
            let data = owner.give(z)?;
            if let Some(part) = self.cards.get(to).and_then(|c| c.part.as_ref()) {
                part.take(z, &data);
            }
        }
        for (card, count) in self.cards.iter_mut().zip(given) {
            match card.part.as_mut() {
                Some(part) if *count > 0 => part.moved(),
                _ => card.part = None,
            }
        }
        self.moves += 1;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cards_get_layers_by_their_speed() {
        let (given, time) = plan(&[300.0, 100.0], &[400, 400], 400, 1e-3).unwrap();
        assert_eq!(given, [300, 100]);
        assert!((time - 1.001).abs() < 1e-9);
    }

    #[test]
    fn a_card_too_slow_to_help_is_left_out() {
        // Two layers on the slow card would take longer than all of them on the fast one.
        assert_eq!(plan(&[1.0, 1000.0], &[100, 100], 100, 0.0).unwrap().0, [0, 100]);
        // It would help a little, but less than the exchange costs.
        assert_eq!(plan(&[100.0, 1000.0], &[100, 100], 100, 0.02).unwrap().0, [0, 100]);
    }

    #[test]
    fn a_full_card_passes_layers_on() {
        assert_eq!(plan(&[900.0, 100.0], &[60, 400], 100, 0.0).unwrap().0, [60, 40]);
        assert!(plan(&[900.0, 100.0], &[60, 30], 100, 0.0).is_none());
    }

    #[test]
    fn every_layer_is_given_once() {
        for layers in 6..200 {
            let (given, _) = plan(&[7.0, 3.0, 5.3], &[90, 70, 80], layers, 0.0).unwrap();
            assert_eq!(given.iter().sum::<usize>(), layers);
            assert!(given.iter().zip([90, 70, 80]).all(|(g, most)| *g <= most && *g != 1));
        }
    }

    /// A channel along x with a body, an inlet on the body's upper face, a fan, a porous block, a
    /// turning part, slip sides along y and a probe over most of it.
    fn channel() -> Setup {
        use crate::gpu::lattice::{self as lb, ProbeGpu, RegionGpu};
        let size = [24, 16, 20];
        let mut info = Vec::new();
        for z in 0..size[2] {
            for y in 0..size[1] {
                for x in 0..size[0] {
                    let body = (6..10).contains(&x) && (4..9).contains(&y);
                    info.push(match (x, y, z) {
                        (0, ..) => lb::cell(lb::VELOCITY, 0, 0, 0, 0),
                        (23, ..) => lb::cell(lb::PRESSURE, 0, 0, 0, 0),
                        // Looks up, at the air above the body.
                        (_, _, 9) if body => lb::cell(lb::VELOCITY, 5, 0, 1, 0) | lb::BODY_FACE,
                        (_, _, 3..9) if body => lb::cell(lb::SOLID, 0, 0, 0, 0),
                        (12, _, 4..16) => lb::cell(lb::FLUID, 1, 0, 0, 0),
                        (14, _, 4..16) => lb::cell(lb::FLUID, 0, 1, 0, 0),
                        (16..=21, 4..12, 5..15) => {
                            let blade = (18..20).contains(&x) && (6..14).contains(&z);
                            lb::cell(lb::FLUID, 0, 0, 0, 1) | if blade { lb::REST_BODY | (1 << lb::REST_SHIFT) } else { 0 }
                        }
                        _ => lb::FLUID,
                    });
                }
            }
        }
        let mut inlets = [[0.0; 4]; INLETS];
        inlets[0] = [0.05, 0.0, 0.01, 0.0];
        inlets[1] = [0.0, 0.0, 0.04, 0.0];
        Setup {
            size,
            info,
            tau: 0.52,
            smagorinsky: 0.16,
            pressure_density: 1.0,
            gravity: [0.0, 0.0, 1e-5],
            sides: [2, 2, 1, 1, 0, 1],
            fans: vec![FanGpu { axis: [1.0, 0.0, 0.0, 1e-4], centre: [12.5, 8.0, 10.0, 0.0], shape: [0.0; 4] }],
            porous: vec![[0.01, 0.02]],
            regions: vec![RegionGpu { point: [19.0, 8.0, 10.0, 0.0], axis: [0.0, 1.0, 0.0, 0.01], radii: [0.0, 0.0, 0.0, 1.0] }],
            inlets,
            probes: vec![ProbeGpu { lo: [1, 0, 2, 0], hi: [23, 16, 19, 0], dir: [1.0, 0.0, 0.0, 0.0] }],
            grid: None,
            grid_planes: Vec::new(),
        }
    }

    #[test]
    fn a_split_lattice_is_the_whole_one_bit_for_bit_while_layers_move() {
        let Ok(gpu) = crate::gpu::open(None) else {
            eprintln!("no Vulkan card: the split test checks nothing here");
            return;
        };
        let setup = channel();
        let mut whole = Lattice::new(&gpu, &setup).unwrap();
        // Three slabs on the one card, so its rounding is the same.
        let cards = [0..7, 7..13, 13..20]
            .map(|own| Card {
                gpu: Device {
                    device: gpu.device.clone(),
                    queue: gpu.queue.clone(),
                    name: gpu.name.clone(),
                    kind: gpu.kind,
                    limits: gpu.limits.clone(),
                },
                speed: 1.0,
                most: 20,
                part: Some(Lattice::slab(&gpu, &setup, own, 20).unwrap()),
                worked: (0.0, 0),
            })
            .into();
        let mut split = Split { cards, layer: 24 * 16, layers: 20, steps: 0, wall: 0.0, moves: 0 };
        let shares = [None, Some([2, 15, 3]), Some([10, 8, 2]), Some([12, 0, 8]), Some([20, 0, 0])];
        for given in shares {
            if let Some(given) = given {
                split.give(&given).unwrap();
            }
            // An odd number, so both copies take their turn.
            split.advance(37).unwrap();
            whole.advance(37).unwrap();
            let (a, b) = (split.moments().unwrap(), whole.moments().unwrap());
            assert_eq!(a.len(), b.len());
            assert!(b.iter().any(|v| v[1].abs() > 1e-3) && b.iter().flatten().all(|v| v.is_finite()));
            let wrong = a.iter().zip(&b).position(|(a, b)| a.map(f32::to_bits) != b.map(f32::to_bits));
            assert_eq!(wrong, None, "after {given:?}");
            let (p, q) = (split.probe().unwrap()[0], whole.probe().unwrap()[0]);
            assert!(p[3] == q[3] && (p[0] - q[0]).abs() < 1e-3 * q[0].abs(), "{p:?} {q:?}");
        }
        assert_eq!(split.moves, 4);
    }
}
