"""Recompute the within-study comparisons in sections/blur.tex (standard library).

Inputs are the authors' published, rounded sequence summaries. They cannot
recover run-level variances, missing experimental cells, or odometry outputs.
"""
from itertools import combinations
from statistics import mean, median

# Gjerde et al., DOI 10.1145/3653946.3653970, Table 1, p. 159.
# Convert metres printed to three decimal places to integer millimetres.
# Preserve the authors' sequence labels (including V1) and equation numbers.
SEQUENCES = "MH1 MH2 MH3 MH4 MH5 V1 V12 V13 V21 V22 V23".split()
ATE_MM = {
    "SalientDSO":        (69, 97, 273, 232, 205, 148, 357, 738, 325, 220, 668),
    "SalientDSO Deblur": (70, 89, 287, 216, 263, 202, 330, 636, 305, 160, 691),
    "Ours eq. 5":        (76, 92, 281, 229, 210, 251, 326, 492,  85, 152, 687),
    "Ours eq. 6":        (71, 89, 282, 230, 202, 162, 333, 629,  85, 168, 613),
}


def counts(differences):
    """Lower, tied at the table's precision, higher."""
    return (sum(d < 0 for d in differences), sum(d == 0 for d in differences),
            sum(d > 0 for d in differences))


def omit(values, label):
    i = SEQUENCES.index(label)
    return values[:i] + values[i + 1:]


def check_gjerde():
    assert len(set(SEQUENCES)) == len(SEQUENCES) == 11
    assert all(len(row) == len(SEQUENCES) for row in ATE_MM.values())
    original, deblurred, eq5, eq6 = ATE_MM.values()
    print("Gjerde 等，表 1。各序列等权，原表以米为单位，保留三位小数。")
    print("序列", *ATE_MM, sep=" | ")
    for name, *values in zip(SEQUENCES, *ATE_MM.values()):
        print(name, *(f"{v / 1000:.3f}" for v in values), sep=" | ")

    print("方法 | 均值 (m) | 中位数 (m) | 去掉 V21 后的均值 (m)")
    for name, row in ATE_MM.items():
        print(f"{name} | {mean(row) / 1000:.6f} | {median(row) / 1000:.3f}"
              f" | {mean(omit(row, 'V21')) / 1000:.4f}")
    assert [round(mean(r)) for r in ATE_MM.values()] == [303, 295, 262, 260]
    assert [median(r) for r in ATE_MM.values()] == [232, 263, 229, 202]

    print("逐序列配对差（前项减后项） | 降/平/升 | 均值 (mm) | 中位数 (mm)"
          " | 去掉 V21 后的均值 (mm)")
    for (a, before), (b, after) in combinations(ATE_MM.items(), 2):
        delta = [y - x for x, y in zip(before, after)]
        print(f"{b} − {a} | {'/'.join(map(str, counts(delta)))}"
              f" | {mean(delta):+.3f} | {median(delta):+g}"
              f" | {mean(omit(delta, 'V21')):+.3f}")
        if before is original:
            for tag, sign in [("下降", -1), ("持平", 0), ("上升", 1)]:
                names = [s for s, d in zip(SEQUENCES, delta)
                         if (d > 0) - (d < 0) == sign]
                print("   ", tag, len(names), *names)
        if before is original and after is deblurred:
            assert counts(delta) == (6, 0, 5) and median(delta) == -8
            print(f"    去掉 V13 后的配对差均值 {mean(omit(delta, 'V13')):+.1f} mm")
            assert mean(omit(delta, "V13")) == 1.9
        if before is original and after is eq5:
            assert counts(delta) == (6, 0, 5) and median(delta) == -3
        if before is original and after is eq6:
            assert counts(delta) == (8, 0, 3) and median(delta) == -8
            assert mean(omit(delta, "V21")) == -22.8
        if before is deblurred and after is eq6:
            assert counts(delta) == (6, 1, 4) and median(delta) == -5
            v21 = delta[SEQUENCES.index("V21")]
            assert v21 == -220 and sum(delta) == -385
            assert mean(omit(delta, "V21")) == -16.5
            print(f"    V21 占净降幅 {v21 / sum(delta):.2%}")
        if before is eq5 and after is eq6:
            assert counts(delta) == (5, 1, 5) and median(delta) == 0


def check_yang():
    # Yang, DOI 10.48730/7ahz-s343, Tables 5.1 and 5.4, pp. 127 and 130.
    # Table 5.1: fr1-360, fr1-desk, fr1-desk2, fr1-room, fr1-rpy, fr3-rpy, fr1-xyz.
    orb = (.200037, .0179495, .066585, .069272, .0248158, .8140617, .0098497)
    eid = (.188247, .0303257, .0261665, .061698, .0217395, 1.099708, .0099305)
    assert len(orb) == len(eid) == 7
    comparison = counts([y - x for x, y in zip(orb, eid)])
    print("Yang，表 5.1，EID-SLAM 相对 ORB-SLAM3 误差降/平/升", comparison)
    assert comparison == (4, 0, 3)

    # Table 5.4: corridor1 through corridor5. Absolute times in seconds.
    baseline = (.03297182, .03281996, .0336072, .03328383, .0361146428)
    selected = (.03461313, .03472322, .03366856, .03697286, .04134231)
    reported = (.110835423, .049779174, .057990735, .001825837, .251015772)
    assert len(baseline) == len(selected) == len(reported) == 5
    delta = [y / x - 1 for x, y in zip(baseline, selected)]
    print("Yang，表 5.4，跟踪耗时相对增加量。")
    for i, (x, y) in enumerate(zip(delta, reported), 1):
        print(f"corridor{i}    由两列时间计算 {x:7.3%}    原表末列 {y:7.3%}")
    print(f"逐序列相对增幅均值 {mean(delta):.3%}")
    print(f"原表末列均值 {mean(reported):.3%}")
    print(f"平均时间之比减一 {mean(selected) / mean(baseline) - 1:.3%}")
    assert round(100 * mean(delta), 2) == 7.30
    assert round(100 * mean(reported), 2) == 9.43


if __name__ == "__main__":
    check_gjerde()
    check_yang()
