"""One plane frame of a regular concrete building: loads, load combinations and checks."""
import math
import concrete, frame

HEAVY = 24000.0       # N/m3, reinforced concrete


def number(data, name, low, high, default=None):
    v = data.get(name, default)
    if type(v) not in (int, float) or not math.isfinite(v) or not low <= v <= high:
        raise ValueError(f"{name} must be a number from {low} to {high}")
    return float(v)


def read(data):
    b = {"name": str(data.get("name", "Frame"))[:80]}
    for key, low, high in (("bays", 1.0, 15.0), ("storeys", 2.0, 8.0)):
        items = data.get(key)
        if not isinstance(items, list) or not 1 <= len(items) <= 20:
            raise ValueError(f"{key} must be a list of 1 to 20 lengths in metres")
        b[key] = [number({key: v}, key, low, high) for v in items]
    b["spacing"] = number(data, "frame_spacing", 1, 12)
    b["fc"], b["fy"] = number(data, "concrete_mpa", 17, 70), number(data, "steel_mpa", 250, 550)
    b["slab"] = number(data, "slab_thickness", 0.08, 0.4)

    def section(s, what):
        return number(s, "width", 0.15, 2), number(s, "depth", 0.15, 2.5)
    b["beam"] = section(data["beam"], "beam")
    columns = data["columns"] if isinstance(data["columns"], list) else [data["columns"]]
    if len(columns) not in (1, len(b["storeys"])):
        raise ValueError("give one column size, or one for each storey from the ground up")
    b["columns"] = [section(c, "column") for c in columns] * (len(b["storeys"]) if len(columns) == 1 else 1)
    loads = data.get("loads_kpa", {})
    b["finish"], b["partition"] = number(loads, "finishes", 0, 20, 1.5), number(loads, "partitions", 0, 20, 1.0)
    b["live"], b["roof_live"] = number(loads, "live", 0, 30, 2.0), number(loads, "roof_live", 0, 30, 1.0)
    b["walls"] = number(data, "wall_on_beams_kn_per_m", 0, 50, 0)
    side = data.get("sideways", {})
    b["shear"] = number(side, "share_of_weight", 0, 0.5, 0)
    b["cd"], b["drift"] = number(side, "drift_factor", 1, 8, 4.5), number(side, "drift_limit", 0.002, 0.03, 0.02)
    b["soil"] = number(data, "soil_kpa", 20, 1000, 0) if "soil_kpa" in data else None
    return b


def model(b):
    f, xs, ys = frame.Frame(), [0.0], [0.0]
    for v in b["bays"]:
        xs.append(xs[-1] + v)
    for v in b["storeys"]:
        ys.append(ys[-1] + v)
    joint = [[f.joint(x, y, "xyr" if l == 0 else "") for x in xs] for l, y in enumerate(ys)]
    e = 4700 * math.sqrt(b["fc"]) * 1e6
    columns, beams = {}, {}
    for l in range(len(b["storeys"])):
        w, h = b["columns"][l]
        for i in range(len(xs)):
            columns[(l, i)] = f.member(joint[l][i], joint[l + 1][i], e, w * h, 0.70 * w * h ** 3 / 12)     # cracked stiffness
        w, h = b["beam"]
        for i in range(len(b["bays"])):
            beams[(l, i)] = f.member(joint[l + 1][i], joint[l + 1][i + 1], e, w * h, 0.35 * w * h ** 3 / 12)
    return f, joint, columns, beams, ys


def line_loads(b, floor):
    """Dead and live load on a beam in N/m. The slab is taken to carry everything to these beams."""
    roof = floor == len(b["storeys"]) - 1
    w, h = b["beam"]
    dead = (HEAVY * b["slab"] + 1000 * (b["finish"] + (0 if roof else b["partition"]))) * b["spacing"]
    dead += HEAVY * w * max(0.0, h - b["slab"]) + (0 if roof else 1000 * b["walls"])
    return dead, 1000 * (b["roof_live"] if roof else b["live"]) * b["spacing"]


def along(ends, w, length):
    """Bending moment at 25 points, sagging positive (N m)."""
    return [-ends[2] + ends[1] * x + w * x * x / 2 for x in (length * i / 24 for i in range(25))]


def study(b):
    f, joint, columns, beams, ys = model(b)
    floors = range(len(b["storeys"]))
    dead = {beams[(l, i)]: -line_loads(b, l)[0] for l, i in beams}
    own = {joint[l + 1][i]: (0, -HEAVY * b["columns"][l][0] * b["columns"][l][1] * b["storeys"][l], 0) for l, i in columns}

    def live(rule):
        return {beams[(l, i)]: -line_loads(b, l)[1] for l, i in beams if rule(l, i)}
    basic = {"D": f.analyse(own, dead), "L": f.analyse({}, live(lambda l, i: True)),
             "L1": f.analyse({}, live(lambda l, i: (l + i) % 2 == 0)), "L2": f.analyse({}, live(lambda l, i: (l + i) % 2 == 1))}
    level = [sum(line_loads(b, l)[0] * s for s in b["bays"]) + sum(-own[j][1] for j in joint[l + 1]) for l in floors]
    weight, base = sum(level), 0.0
    if b["shear"]:
        base = b["shear"] * weight
        moment = sum(level[l] * ys[l + 1] for l in floors)
        push = {l: base * level[l] * ys[l + 1] / moment for l in floors}
        basic["E"] = f.analyse({joint[l + 1][i]: (push[l] / len(joint[0]), 0, 0) for l in floors for i in range(len(joint[0]))}, {})
    combos = [{"D": 1.4}] + [{"D": 1.2, k: 1.6} for k in ("L", "L1", "L2")]
    if base:
        combos += [{"D": 1.2, "L": 1.0, "E": s} for s in (1, -1)] + [{"D": 0.9, "E": s} for s in (1, -1)]
    loads = {"D": dead, "L": live(lambda l, i: True), "L1": live(lambda l, i: (l + i) % 2 == 0), "L2": live(lambda l, i: (l + i) % 2 == 1), "E": {}}

    def mix(combo, member):
        ends = [sum(k * basic[c][1][member][n] for c, k in combo.items()) for n in range(6)]
        return ends, sum(k * loads[c].get(member, 0.0) for c, k in combo.items())
    fc, fy, problems, notes = b["fc"], b["fy"], [], []
    out = {"name": b["name"], "beams": [], "columns": [], "footings": [], "drift": []}
    width, depth = (1000 * v for v in b["beam"])
    for (l, i), m in sorted(beams.items()):
        length, top, bottom, shear = b["bays"][i], 0.0, 0.0, 0.0
        for combo in combos:
            ends, w = mix(combo, m)
            line = along(ends, w, length)
            top, bottom = min(top, *line), max(bottom, *line)
            shear = max(shear, abs(ends[1]), abs(ends[4]))
        steel = [concrete.beam_steel(v * 1000, width, depth, fc, fy) for v in (top, bottom)]
        need, most = concrete.beam_shear(shear, width, depth, fc)
        sides = (i > 0) + (i < len(b["bays"]) - 1)
        least = length / (16, 18.5, 21)[sides] * (0.4 + fy / 700)
        where = f"beam, floor {l + 1}, bay {i + 1}"
        if None in steel:
            problems.append(where + ": too small for bending")
        elif max(steel) > 0.018 * width * (depth - 60):
            notes.append(where + ": a lot of steel; the bars may not fit")
        if need > most:
            problems.append(where + ": too small for shear")
        if depth / 1000 < least - 1e-9:
            notes.append(f"{where}: shallower than {least:.2f} m, so sagging must be calculated")
        out["beams"].append({"floor": l + 1, "bay": i + 1, "top_moment_knm": round(-top / 1000, 1), "bottom_moment_knm": round(bottom / 1000, 1),
                             "shear_kn": round(shear / 1000, 1), "top_steel_mm2": steel[0] and round(steel[0]), "bottom_steel_mm2": steel[1] and round(steel[1]),
                             "stirrup_force_kn": round(need / 1000, 1)})
    for (l, i), m in sorted(columns.items()):
        w, h = (1000 * v for v in b["columns"][l])
        cases = []
        for combo in combos:
            ends, _ = mix(combo, m)
            for axial, moment in ((ends[0], ends[2]), (-ends[3], ends[5])):
                small = axial * (0.015 + 0.03 * h / 1000)                    # least eccentricity
                cases.append((axial, 1000 * max(abs(moment), small)))
        ratio = concrete.column_steel(cases, w, h, fc, fy)
        where = f"column, storey {l + 1}, line {i + 1}"
        if min(c[0] for c in cases) < 0:
            notes.append(where + ": pulled upwards in one load case; check uplift")
        if ratio is None:
            problems.append(where + ": too small, even with 4 % steel")
        elif ratio > 0.03:
            notes.append(where + ": more than 3 % steel; the bars may not fit where they overlap")
        if 1.2 * b["storeys"][l] / (0.3 * h / 1000) > 100:
            problems.append(where + ": far too slender")
        out["columns"].append({"storey": l + 1, "line": i + 1, "axial_kn": round(max(c[0] for c in cases) / 1000, 1),
                               "moment_knm": round(max(c[1] for c in cases) / 1e6, 1), "steel_percent": ratio and round(100 * ratio, 2)})
    for i, j in enumerate(joint[0]):
        service = basic["D"][2][j][1] + basic["L"][2][j][1]
        item = {"line": i + 1, "service_load_kn": round(service / 1000, 1)}
        if b["soil"]:
            item["square_pad_m"] = math.ceil(math.sqrt(1.1 * service / 1000 / b["soil"]) * 20) / 20       # 10 % for the pad itself
        out["footings"].append(item)
    if base:
        side = [basic["E"][0][j[0]][0] for j in joint]
        above = [sum(level[l:]) + sum(line_loads(b, k)[1] * s for k in floors if k >= l for s in b["bays"]) for l in floors]
        for l in floors:
            move, high = side[l + 1] - side[l], b["storeys"][l]
            share = sum(push[k] for k in floors if k >= l)
            second = above[l] * move / (share * high)
            out["drift"].append({"storey": l + 1, "drift": round(b["cd"] * move / high, 5), "second_order": round(second, 3)})
            if b["cd"] * move / high > b["drift"]:
                problems.append(f"storey {l + 1}: sways {b['cd'] * move / high:.4f}, more than {b['drift']:g}")
            if second > 0.05:
                notes.append(f"storey {l + 1}: second-order effects matter ({second:.2f}); this tool leaves them out")
    out.update(weight_kn=round(weight / 1000, 1), base_shear_kn=round(base / 1000, 1), problems=problems, notes=notes)
    total = sum(r[1] for n, r in enumerate(basic["D"][2]) if n in joint[0])
    if abs(total - weight) > 1e-6 * weight:
        raise ValueError("the forces do not balance")                       # guards against a mistake in this program
    out["diagram"] = [{"member": m, "ends": [f.joints[f.members[m][0]], f.joints[f.members[m][1]]],
                       "moments": along(*mix(combos[1], m), f.geometry(m)[0])} for m in [*columns.values(), *beams.values()]]
    return out
