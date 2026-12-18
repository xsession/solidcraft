# X-ray tube and detector

Three studies cover an X-ray system from the tube to the detector. None uses the design's
bodies: each describes its own parts in a form.

| Study | Made with | It tells you |
|---|---|---|
| [Heat in the anode](#heat-in-the-anode) | Project › New X-ray Anode Heat Study | How hot the focal spot, the anode and the housing get, and what power the tube takes for how long |
| [Steering the beam](#steering-the-beam) | Project › New X-ray Tube Steering Study | How far an electromagnet moves the focal spot and turns the beam |
| [The detector's scintillator](#the-detectors-scintillator) | Project › New Scintillator Study | A detector pixel's signal, noise, crosstalk and efficiency |

## Heat in the anode

About 1 % of the electrons' power leaves the tube as X-rays. The rest heats the place they land
on. The study follows that heat over a list of exposures.

![The anode heat study's results: temperatures over six scans](../images/study-anode-heat.png)

### Set it up

**Input data › Sources** holds the form (`multiphysics.xray_anode.set`):

- **Anode**: diameter, bore, the track's diameter, the turns a second, the anode's angle and the
  focal spot. The layers are typed from the heated face, for example
  `tungsten 1.5; molybdenum 12; graphite 30` (material and thickness in mm). *Track diameter*
  and *Rotation* both 0 make a fixed anode with the spot at its centre.
- **Housing**: its heat capacity with the oil, what its cooler gives the room, and what the
  bearing conducts.
- **Room and limits**: the temperatures the focal spot, the anode and the housing must not pass.
  Take them from the tube's data sheet.
- **Exposures**: voltage, current, time and the pause after each. The list is gone through as
  often as *Repeats* says.

### Read the results

![The rating chart and the anode's cross-section](../images/study-anode-section.png)

- The **focal spot's, the track's and the anode's mean temperature** over time, each beside its
  limit, and a warning where a limit was passed: which, when, in which exposure and round.
- The **heat held** and the heat the anode takes to its limit, in joules and in heat units
  (1 J is 1.35 HU).
- The **rating chart**: the power the cold tube takes for each exposure time, and whether the
  focal spot or the anode limits it.
- The **cross-section** of the disc at the hottest moment: the axis on the left, the rim on the
  right, the heated face on top.

### How it works

A place of a turning anode's track is heated only while the spot passes it, some microseconds.
It rises as a surface under a steady flux does. The track's mean flux spreads through the disc,
which is solved in its cross-section (radius and depth), with radiation from its faces to the
housing. The housing is one temperature.

!!! warning "Assumptions"
    The metals' conductivity and heat capacity are fixed, near 1000 °C. The disc is flat, without
    its bevel. The rating chart leaves radiation out, which errs on the safe side. The default
    limits (2600, 1300 and 80 °C) are placeholders for your tube's own.

## Steering the beam

X-rays have no charge, so no magnet turns them. A magnet beside the tube moves the electron beam,
and with it the focal spot on the anode. The X-rays that pass the fixed opening then run in
another direction.

![The tube steering study's results: a slider for the current, and what the beam does at it](../images/study-tube-steering.png)

Set the tube, up to 8 coils with optional cores, and a range of currents to try
(`multiphysics.xray_tube.set`). One run follows the beam at every current. **Point Parameters**
then has a slider for the current, with the beam's turn, its shift on the detector, the focal
spot's shift and size, and the strongest field. With the wire's diameter each coil also gets its
resistance, heat and the voltage a quick change needs.

Left out: the focusing cup, the electrons' repulsion, a yoke that closes the magnet's circuit,
magnetic parts of the tube, and eddy currents in its metal.

## The detector's scintillator

The study follows X-rays into the crystal pixels of a CT detector, and the light they make to the
photodiodes (`multiphysics.scintillator.create`). One pixel and its neighbours stand for the
whole array.

![The scintillator study's results](../images/study-scintillator.png)

- **Beam**: the tube's voltage, filters, the patient or a phantom, and the dose rate at the
  detector.
- **Crystal pixels**: GOS, CsI, CdWO₄ or LYSO, thickness, pitch and the white wall between
  pixels.
- **Room light on the detector**: typed in lux, or taken from an [optical study](optics.md) of
  the detector's box with *Take its room light*.

The results give the spectrum, the energy absorbed and the light collected by depth, crosstalk
between pixels, the detective quantum efficiency, a pixel's current and noise per reading, and
the room light against the X-ray signal.

Not modelled: scatter from the patient, afterglow, the electrons' range in the crystal, and the
readout's electronic noise.
