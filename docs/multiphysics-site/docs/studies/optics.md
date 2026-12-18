# Optics

An optical study follows rays of light among the design's bodies: LED lighting, light guides,
light curtains, room light leaking into a dark box, and the colours of prisms and gratings.

![A disc on a table before a wall, with the LED, the two spectrum meters and the camera marked](../images/study-optics-disc.png)

## Set it up

1. **Project › New Optical Study** (`multiphysics.optics.create`).
2. **Input data › Sources › Surfaces**: bodies absorb light until you give them a surface.

    | Surface | For |
    |---|---|
    | Mirror | Polished or metallised parts, with a reflectance |
    | Diffuse | White plastic, paint |
    | Clear | Lenses, light guides, windows: a refractive index (PMMA 1.49, polycarbonate 1.585, glass 1.52), and an Abbe number for colours |
    | Grating | A DVD (740 nm between grooves), a CD (1600 nm), a ruled grating |
    | Foam | A sponge over an air intake |

3. Place **light sources** with a direction, a half-intensity angle and a power.
4. Place what measures:

    | Item | It gives |
    |---|---|
    | Receiver | The power on a photodiode's disc; pair it with an emitter for a light curtain |
    | Detector plane | Irradiance and lux on a grid, drawn as a heat map on the model |
    | Spectrum meter | The light at a point or over an area by wavelength, with its colour and colour temperature |
    | Camera | A picture of the lit design. **Camera from this view** takes the view of the moment |

5. **Run**.

## Read the results

![The rendered picture and the spectra in the results panel](../images/study-optics-results.png)

**Results › Point Parameters** shows the pictures, each spectrum meter's spectrum with its lux,
peak wavelength, CIE colour and colour temperature, every receiver's power, each detector plane's
peak, mean and uniformity, the far-field intensity, and the power each body absorbed.

![The picture the camera drew, with the rainbow the disc throws](../images/study-optics-render.png)

*The camera's picture of the same study. The disc's grooves send each colour its own way, so the
white LED's light lands on the wall as a spectrum.*

## Light curtains and dark boxes

- **Light curtain**: name the bodies that stand for what the curtain must detect as *test
  objects*. The run is traced with and without them, and each receiver is reported as clear or
  blocked, with its crosstalk from the other emitters.
- **Room light leaking in**: give the room's illuminance, place a detector plane where no light
  should arrive, and an *Opening to the room* over each intake, fan and gap. The run follows rays
  back from the plane, so it finds leaks of a millionth of the room's light.

## Know before trusting a number

- The counts are Monte Carlo: a count of N rays varies by about 1/√N. A small receiver needs many
  rays.
- Interference and polarisation are not modelled, and diffraction only at a grating surface.
- A camera gathers each place's light from around it, so sharp shadow edges are a little soft.
