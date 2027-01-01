"""Check PBO correlations in XYZ and NEU; run with pbopos on PATH."""
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


def test_pbopos():
    # On the equator at longitude zero, (N, E, U) = (Z, Y, X).
    # Q has diagonal (4, 9, 16) and correlations (1/2, -1/4, 1/8).
    scales = (0.1, 1.0, 2.0)
    header = f"{'Static':60}POS MODE/PRIORI (meter)\n{'':60}END OF HEADER\n"
    rows = [f"test {58849+i} 6378137 0 0 4 9 16 3 -2 1.5 {s}\n"
            for i, s in enumerate(scales)]
    with TemporaryDirectory() as work:
        path = Path(work, "pos_2020001_test")
        path.write_text(header + "".join(rows))
        run(["pbopos", "test", path.name], cwd=work, check=True)
        lines = Path(work, "TEST.wum.rapid_igs14.pos").read_text().splitlines()

    for row, s in zip(lines[-len(scales):], scales):
        fields = row.split()
        values = list(map(float, fields[6:12] + fields[18:24]))
        expected = [2*s, 3*s, 4*s, .5, -.25, .125,
                    4*s, 3*s, 2*s, .125, -.25, .5]
        assert values == [round(v, 5) for v in expected], (s, values, expected)


if __name__ == "__main__":
    test_pbopos()
