# Corrosion of contacts

How fast a connector, a slip ring or a coated terminal tarnishes and corrodes, and what that does
to the contact's resistance over the years.

![The contact corrosion study's results for a slip ring](../images/study-corrosion.png)

## Set it up

**Project › New Contact Corrosion Study** (`multiphysics.corrosion.create`). The study uses no
bodies of the design. **Input data › Sources** holds the form:

- **Air and use**: periods that repeat in turn until the years are over. Each has its days,
  temperature, relative humidity, gases (H₂S, NO₂, SO₂, HCl and ozone in ppb), the current, and
  how often a place of the contact is slid over. *Outdoors* uses the rates of metal in the open,
  with settling salt.
- **Surfaces**: layers from the outside in, typed as `gold 0.4 300; nickel 2 60; copper`: the
  metal, its thickness in µm and its pores per cm².
- **Contact** between two of the surfaces: its force and, if you have them, the film's
  properties.

![The settings: air, gases, current and sliding for each period](../images/study-corrosion-setup.png)

## Read the results

- The **contact's resistance** when new, at the end and at its worst day, and the day it passed
  the limit.
- For each surface the **film** and the **metal lost**, when a coating was gone, and what is
  outside now.
- Each period's **humidity at the surface** and its ISA-71.04 class, from G1 (mild) to GX
  (severe).

What counts is the humidity at the surface: warmer than the air it is drier, colder it can gather
dew.

!!! warning "What is measured and what is assumed"
    Silver and copper films indoors follow published measurements of the rates over humidity,
    temperature and gases; outdoor rates follow ISO 9223. The film's resistivity, its breakdown,
    how much sliding wipes off and how far products creep out of pores are **assumptions**. Set
    them from your own measurements before trusting a resistance in ohms. The years a film takes
    are far better known than the resistance it gives.

Not modelled: fretting, whiskers, organic films and the arcs of a switching contact.
