# Frame First Check

A quick first check of beam, column and footing sizes for a regular concrete building frame, before the engineer starts.

**Created and owned by Shoukhin.** Python 3.10 or later, standard library only.

> **This does not replace a structural engineer.** It helps you see early that a column is far too small. A licensed engineer must design and approve anything that is built.

![Bending moments of the example frame](docs/moments.svg)

An architect sketches 300 x 300 columns for a six-storey house. Is that anywhere near enough? Describe one frame of the building and run:

    python tool.py example.json

You get, for the worst of the load combinations:

- bending moments and the steel area for each beam, top and bottom
- axial force, moment and steel percentage for each column
- the load on each footing, and a pad size for your soil pressure
- the sway of each storey
- a list of members that are too small

The exit status is 1 when a member is too small.

## The file

See [example.json](example.json). Lengths are in metres and floor loads in kPa. `frame_spacing` is the distance between frames; the slab is taken to carry its whole load to the beams of this frame. `share_of_weight` is the sideways force as a share of the building's weight. Ask your engineer for it.

## Method and checks

The frame is solved with the stiffness method, using cracked sections (0.35 for beams, 0.70 for columns). Strength follows ACI 318-19 in SI units. Live load is also placed on alternate bays.

The solver was compared with OpenSees on 25 random frames of up to nine storeys: every movement, member force and support force agreed to 11 digits. The tests also compare it with textbook formulas, and the column strength with a separate strip-by-strip calculation.

## Limits

One regular plane frame at a time, with fixed feet. It leaves out twisting, forces along the building, second-order effects, joints, bar details, the slab, punching, settlement and fire. You choose the sideways force; the tool does not work out wind or earthquake loads from a building code.

## Tests

    python -m unittest -v

The tests run on Linux and Windows with Python 3.10 and 3.13.

## License

MIT
