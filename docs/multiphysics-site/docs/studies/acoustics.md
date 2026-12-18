# Acoustics

An acoustic study hears the design: sound sources and microphones around or inside its bodies,
and the sound level everywhere in the air.

![The sound level in and around a casing with a fan inside, as a cut plot](../images/study-acoustics.png)

## Set it up

1. **Project › New Acoustic Study** (`multiphysics.acoustics.create`). The air is around the
   bodies, with a margin, or inside them.
2. **Input data › Sources**: place a sound source at a picked or typed point. Give its level at
   one metre and its signal: a tone, band noise, a single pulse, or a sweep.
3. Place microphones the same way, up to 32.
4. **Run**.

The bodies' faces reflect sound and lose the fraction you set as their wall absorption. The
domain's sides let sound out unless you list them as rigid, such as a floor.

## Read the results

**Results › Point Parameters** shows, for each microphone, its level, A-weighted level and peak.
For the chosen microphone it shows:

- the spectrum with its third-octave bands;
- the spectral peaks with their bandwidth and Q. A sharp peak (high Q) is a resonance, such as
  the air inside a casing ringing;
- the loudest places in the air, overall and at each map frequency.

**Save WAV** writes a microphone's sound as a WAV file to listen to. **Cut Plots** and **Surface
Plots** draw the sound level over the model.

## Know before trusting a number

- The grid is cubic and has at most 64 cells a side. Results are valid up to about
  `c / (10 × cell size)`; the panel says the limit. Higher frequencies need a smaller domain.
- The walls stay still: they reflect or absorb. Their own resonances are a
  [vibration study](vibration.md).
