"""First check of a concrete frame: are the beams and columns about the right size?

  python tool.py example.json
  python tool.py example.json --svg moments.svg --json result.json

Exit status: 0 no problem found, 1 a member is too small, 2 error.
This does not replace a structural engineer. Created and owned by Shoukhin."""
import argparse, json, sys
from pathlib import Path
from xml.sax.saxutils import escape
import building

WARNING = "First check of one plane frame. A licensed structural engineer must design and approve the real structure."


def picture(r):
    xs = [p[0] for d in r["diagram"] for p in d["ends"]]
    ys = [p[1] for d in r["diagram"] for p in d["ends"]]
    k = min(820 / (max(xs) or 1), 620 / max(ys))
    high, most = max(ys) * k + 120, max(abs(v) for d in r["diagram"] for v in d["moments"]) or 1
    s = min(38.0, 0.35 * k * 3) / most

    def at(x, y):
        return 60 + x * k, high - 60 - y * k
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {max(xs) * k + 120:.0f} {high + 40:.0f}" font-family="sans-serif"><rect width="100%" height="100%" fill="#fff"/>']
    for d in r["diagram"]:
        (x1, y1), (x2, y2) = (at(*p) for p in d["ends"])
        length = ((x2 - x1) ** 2 + (y2 - y1) ** 2) ** 0.5
        nx, ny = -(y2 - y1) / length, (x2 - x1) / length                    # drawn on the side that is pulled
        n = len(d["moments"]) - 1
        curve = " ".join(f"{x1 + (x2 - x1) * i / n + nx * v * s:.1f},{y1 + (y2 - y1) * i / n + ny * v * s:.1f}" for i, v in enumerate(d["moments"]))
        out.append(f'<polygon points="{x1:.1f},{y1:.1f} {curve} {x2:.1f},{y2:.1f}" fill="#c8553d" fill-opacity=".28" stroke="#c8553d"/>'
                   f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#1d2f3f" stroke-width="3"/>')
    out.append(f'<text x="20" y="26" font-size="16">{escape(r["name"])}: bending moments, 1.2 dead + 1.6 live, largest {most / 1000:.0f} kNm</text>'
               f'<text x="20" y="{high + 20:.0f}" font-size="12">{WARNING}</text></svg>')
    return "".join(out)


def report(r):
    lines = [f"{r['name']}: weight {r['weight_kn']:.0f} kN, sideways push {r['base_shear_kn']:.0f} kN", "",
             "Beams      top moment  bottom moment   shear   top steel  bottom steel"]
    for b in r["beams"]:
        steel = [f"{v} mm2" if v else "TOO SMALL" for v in (b["top_steel_mm2"], b["bottom_steel_mm2"])]
        lines.append(f"F{b['floor']} bay {b['bay']:<3}{b['top_moment_knm']:8.0f} kNm{b['bottom_moment_knm']:11.0f} kNm{b['shear_kn']:6.0f} kN{steel[0]:>12}{steel[1]:>14}")
    lines += ["", "Columns     axial    moment   steel needed"]
    for c in r["columns"]:
        lines.append(f"S{c['storey']} line {c['line']:<2}{c['axial_kn']:7.0f} kN{c['moment_knm']:6.0f} kNm   " + (f"{c['steel_percent']:.2f} %" if c["steel_percent"] else "TOO SMALL"))
    lines += ["", "Footings: " + ", ".join(f"line {x['line']} {x['service_load_kn']:.0f} kN" + (f" (pad {x['square_pad_m']:.2f} m square)" if "square_pad_m" in x else "") for x in r["footings"])]
    if r["drift"]:
        lines.append("Sway: " + ", ".join(f"storey {d['storey']} {d['drift']:.4f}" for d in r["drift"]))
    lines += [""] + ["PROBLEM: " + p for p in r["problems"]] + ["note: " + n for n in r["notes"]]
    if not r["problems"]:
        lines.append("No member is too small in this check.")
    return "\n".join(lines + ["", WARNING])


def main(argv=None):
    p = argparse.ArgumentParser(description="First check of a reinforced concrete frame")
    p.add_argument("building")
    p.add_argument("--json", type=Path)
    p.add_argument("--svg", type=Path)
    a = p.parse_args(argv)
    try:
        r = building.study(building.read(json.loads(Path(a.building).read_text(encoding="utf-8"))))
        if a.svg:
            a.svg.write_text(picture(r), encoding="utf-8")
        if a.json:
            a.json.write_text(json.dumps({**{k: v for k, v in r.items() if k != "diagram"}, "warning": WARNING}, indent=2) + "\n", encoding="utf-8")
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as e:
        print("error:", ("missing " + str(e)) if isinstance(e, KeyError) else e, file=sys.stderr)
        return 2
    print(report(r))
    return 1 if r["problems"] else 0


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", errors="replace")
    raise SystemExit(main())
