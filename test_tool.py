import contextlib, copy, io, json, math, random, tempfile, unittest
import xml.etree.ElementTree as ET
from pathlib import Path
import building, concrete, frame, tool

HERE = Path(__file__).resolve().parent
EXAMPLE = json.loads((HERE / "example.json").read_text(encoding="utf-8"))


class FrameTest(unittest.TestCase):
    def test_beam_fixed_at_both_ends(self):
        f = frame.Frame()
        a, b = f.joint(0, 0, "xyr"), f.joint(6, 0, "xyr")
        c = f.joint(6, 1)
        m = f.member(a, b, 1e10, 0.1, 1e-3)
        f.member(b, c, 1e10, 0.1, 1e-3)
        _, ends, _ = f.analyse(spread={m: -10000})
        line = building.along(ends[m], -10000, 6)
        self.assertAlmostEqual(line[0], -10000 * 36 / 12)            # -wL2/12 at the ends, wL2/24 in the middle
        self.assertAlmostEqual(line[12], 10000 * 36 / 24)

    def test_cantilever(self):
        f = frame.Frame()
        a, b = f.joint(0, 0, "xyr"), f.joint(0, 3)
        f.member(a, b, 2e10, 0.1, 1e-3)
        moves, _, react = f.analyse({b: (1000, 0, 0)})
        self.assertAlmostEqual(moves[b][0], 1000 * 27 / (3 * 2e10 * 1e-3))    # PL3/3EI
        self.assertAlmostEqual(react[a][2], 3000)
        self.assertAlmostEqual(react[a][0], -1000)

    def test_portal_frame_formula(self):
        """Fixed portal with a sideways push: M at the feet = P h (3k+1) / (2(6k+1)), k = Ib h / (Ic L)."""
        f = frame.Frame()
        n = [f.joint(0, 0, "xyr"), f.joint(0, 4), f.joint(6, 4), f.joint(6, 0, "xyr")]
        big = 1e6                                                    # stiff in length, as the formula assumes
        f.member(n[0], n[1], 1e10, big, 1e-3)
        f.member(n[1], n[2], 1e10, big, 2e-3)
        f.member(n[3], n[2], 1e10, big, 1e-3)
        _, _, react = f.analyse({n[1]: (6000, 0, 0)})
        k = 2e-3 * 4 / (1e-3 * 6)
        self.assertAlmostEqual(react[n[0]][2], 6000 * 4 * (3 * k + 1) / (2 * (6 * k + 1)), delta=1)

    def test_random_frames_are_in_balance(self):
        r = random.Random(2)
        for _ in range(5):
            f = frame.Frame()
            rows = [[f.joint(x * 5, y * 3.3, "xyr" if y == 0 else "") for x in range(4)] for y in range(5)]
            load, push = {}, {}
            for y in range(4):
                for x in range(4):
                    f.member(rows[y][x], rows[y + 1][x], 2.5e10, 0.12, r.uniform(1e-3, 3e-3))
                    push[rows[y + 1][x]] = (r.uniform(-1e4, 1e4), r.uniform(-1e5, 0), r.uniform(-1e4, 1e4))
                for x in range(3):
                    load[f.member(rows[y + 1][x], rows[y + 1][x + 1], 2.5e10, 0.1, 2e-3)] = -r.uniform(1e4, 4e4)
            _, _, react = f.analyse(push, load)
            self.assertAlmostEqual(sum(a[0] for a in react) + sum(p[0] for p in push.values()), 0, places=3)
            self.assertAlmostEqual(sum(a[1] for a in react) + sum(p[1] for p in push.values()) + 5 * sum(load.values()), 0, places=3)

    def test_unstable_frame_is_refused(self):
        f = frame.Frame()
        f.member(f.joint(0, 0, "y"), f.joint(5, 0, "y"), 1e10, 0.1, 1e-3)    # can slide away
        with self.assertRaises(ValueError):
            f.analyse()


class ConcreteTest(unittest.TestCase):
    def test_beam_steel_gives_back_the_moment(self):
        area = concrete.beam_steel(120e6, 250, 450, 25, 420)
        a = area * 420 / (0.85 * 25 * 250)
        self.assertAlmostEqual(0.9 * area * 420 * (390 - a / 2) / 1e6, 120, places=6)
        self.assertAlmostEqual(concrete.beam_steel(1e6, 250, 450, 25, 420), 1.4 / 420 * 250 * 390)
        self.assertIsNone(concrete.beam_steel(400e6, 250, 450, 25, 420))

    def test_shear(self):
        need, most = concrete.beam_shear(150e3, 250, 450, 25)
        self.assertAlmostEqual(need, 150e3 / 0.75 - 0.17 * 5 * 250 * 390)
        self.assertAlmostEqual(most, 0.66 * 5 * 250 * 390)

    def test_column_against_strips(self):
        """The same section added up from 20000 thin strips, for neutral axes from shallow to deep."""
        b, h, ratio, fc, fy, cover = 300, 500, 0.02, 28, 420, 60
        for c in (90, 180, 260, 400, 700):
            force = turn = 0.0
            for i in range(20000):
                y = (i + 0.5) * h / 20000
                if y < min(h, 0.85 * c):
                    force += 0.85 * fc * b * h / 20000
                    turn += 0.85 * fc * b * h / 20000 * (h / 2 - y)
            for y in (cover, h - cover):
                strain = 0.003 * (c - y) / c
                stress = max(-fy, min(fy, 2e5 * strain)) - (0.85 * fc if y < 0.85 * c else 0)
                force += stress * ratio * b * h / 2
                turn += stress * ratio * b * h / 2 * (h / 2 - y)
            tension = 0.003 * (h - cover - c) / c
            phi = 0.65 + 0.25 * max(0, min(1, (tension - fy / 2e5) / 0.003))
            most = 0.65 * 0.8 * (0.85 * fc * b * h * (1 - ratio) + fy * ratio * b * h)
            got = concrete.column_point(c, b, h, ratio, fc, fy, cover)
            self.assertAlmostEqual(got[0] / min(most, phi * force), 1, places=3)
            self.assertAlmostEqual(got[1] / (phi * turn), 1, places=3)

    def test_column_limits(self):
        self.assertIsNone(concrete.column_moment(9e6, 300, 400, 0.01, 25, 420))
        self.assertIsNone(concrete.column_moment(-9e5, 300, 400, 0.01, 25, 420))
        low, high = (concrete.column_steel([(800e3, m * 1e6)], 300, 400, 25, 420) for m in (60, 180))
        self.assertLess(low, high)
        self.assertIsNone(concrete.column_steel([(800e3, 900e6)], 300, 400, 25, 420))


class BuildingTest(unittest.TestCase):
    def study(self, **change):
        return building.study(building.read({**copy.deepcopy(EXAMPLE), **change}))

    def test_weight_by_hand(self):
        r = self.study()
        beams = 13 * (3 * ((24 * 0.125 + 3) * 4.2 + 24 * 0.25 * 0.325 + 5) + (24 * 0.125 + 1.5) * 4.2 + 24 * 0.25 * 0.325)
        columns = 4 * 24 * (0.35 * 0.45 * 6.5 + 0.3 * 0.4 * 6.2)
        self.assertAlmostEqual(r["weight_kn"], beams + columns, delta=0.1)
        self.assertAlmostEqual(r["base_shear_kn"], 0.06 * (beams + columns), delta=0.1)
        live = 13 * 4.2 * (3 * 2 + 1.5)
        self.assertAlmostEqual(sum(f["service_load_kn"] for f in r["footings"]), beams + columns + live, delta=0.5)

    def test_symmetric_building_gives_symmetric_results(self):
        c = {(x["storey"], x["line"]): x for x in self.study()["columns"]}
        for s in range(1, 5):
            self.assertAlmostEqual(c[(s, 1)]["axial_kn"], c[(s, 4)]["axial_kn"], delta=0.11)
            self.assertAlmostEqual(c[(s, 2)]["moment_knm"], c[(s, 3)]["moment_knm"], delta=0.11)

    def test_small_members_are_found(self):
        self.assertEqual(self.study()["problems"], [])
        thin = self.study(columns={"width": 0.2, "depth": 0.2}, beam={"width": 0.15, "depth": 0.25})
        self.assertTrue(any("bending" in p for p in thin["problems"]))
        self.assertTrue(any("4 % steel" in p for p in thin["problems"]))
        self.assertTrue(any("sways" in p for p in thin["problems"]))

    def test_no_sideways_load(self):
        r = self.study(sideways={})
        self.assertEqual((r["base_shear_kn"], r["drift"]), (0, []))


class CommandTest(unittest.TestCase):
    def run_tool(self, data, *args):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d, "b.json")
            p.write_text(json.dumps(data), encoding="utf-8")
            out = io.StringIO()
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(out):
                code = tool.main([str(p), "--svg", str(Path(d, "m.svg")), "--json", str(Path(d, "r.json"))])
            if code < 2:
                ET.parse(Path(d, "m.svg"))
                self.assertIn("structural engineer", json.loads(Path(d, "r.json").read_text(encoding="utf-8"))["warning"])
            return code, out.getvalue()

    def test_exit_status_and_warning(self):
        code, text = self.run_tool(EXAMPLE)
        self.assertEqual(code, 0)
        self.assertTrue(text.rstrip().endswith(tool.WARNING))
        self.assertEqual(self.run_tool({**EXAMPLE, "beam": {"width": 0.15, "depth": 0.2}})[0], 1)

    def test_wrong_input(self):
        for change in ({"bays": []}, {"bays": [True]}, {"concrete_mpa": 5}, {"columns": [{"width": 0.3, "depth": 0.3}] * 2}, {"beam": {"width": 0.25}}, {"storeys": [math.inf]}):
            self.assertEqual(self.run_tool({**EXAMPLE, **change})[0], 2, change)


if __name__ == "__main__":
    unittest.main()
