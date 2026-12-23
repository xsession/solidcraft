# Other studies

Airflow and heat are one kind of study. The workspace also has studies of sound, light,
vibration, radio waves, X-rays, corrosion and ionic wind. Each is made from the **Project** menu, set up under
**Input data › Sources** and read under **Results › Point Parameters**, so once you know one you
know where to look in the others.

| Study | Question it answers | Uses the design's bodies |
|---|---|---|
| [Acoustics](acoustics.md) | How loud is it at this microphone, at which frequencies, and where is the air loudest? | Yes |
| [Optics](optics.md) | Where does the light of these LEDs go? Is the light curtain's beam broken? How much room light leaks into the box? What colours does a grating throw? | Yes |
| [Vibration](vibration.md) | At which frequencies do the casing's walls resonate, and how strongly does a point shake? | Yes |
| [Antennas and emission](antenna.md) | Is the antenna matched, how far does it reach, how much of the power becomes heat? How strong a field does this clock make three metres away? | Yes |
| [X-ray tube and detector](xray.md) | How much signal does a CT detector pixel give? How far does a magnet steer the beam? How hot does the anode get? | No |
| [Corrosion of contacts](corrosion.md) | How fast do a connector's or slip ring's surfaces tarnish, and what does that do to the contact's resistance? | No |
| [Ionic wind](ionic-wind.md) | How much air do high-voltage wires push, with what thrust and power? | Yes (in an airflow study) |

[Several graphics cards and servers](servers.md) shows how to run large studies on more than one
machine.

## What they share

- **Everything is a command.** Each button runs a command a script can run too; the pages name
  them. [Scripting a study](../tutorials/scripting.md) shows the way.
- **Runs are kept with their input.** A kept run stores the exact case it came from. Change the
  study and the old results are marked as from an earlier state.
- **Each run says what it left out.** The results end with notes on the assumptions that matter
  for that case. Read them before trusting a number.
- **The same numbers every time.** Studies that use random numbers (rays, X-ray photons) start
  from a fixed seed, so a study gives the same result on every run and machine.

[From nothing to results](../tutorials/zero-to-hero.md) goes through four of these studies from an
empty window, with a narrated video of each.
