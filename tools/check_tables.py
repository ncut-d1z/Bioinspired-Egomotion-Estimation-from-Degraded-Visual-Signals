"""Recompute the two within-study comparisons quoted in sections/blur.tex.

Only tabulated values are used. This does not reproduce an odometry run.
"""
from statistics import mean

# Gjerde et al., DOI 10.1145/3653946.3653970, Table 1, metres.
# Order matches the column names printed in the paper, including V1.
sequences = 'MH1 MH2 MH3 MH4 MH5 V1 V12 V13 V21 V22 V23'.split()
original = (.069, .097, .273, .232, .205, .148, .357, .738, .325, .220, .668)
deblurred = (.070, .089, .287, .216, .263, .202, .330, .636, .305, .160, .691)
joint = (.071, .089, .282, .230, .202, .162, .333, .629, .085, .168, .613)

# Yang, DOI 10.48730/7ahz-s343, Table 5.4, corridor1 through corridor5.
# The absolute tracking times in the first two numeric columns are in seconds.
baseline = (.03297182, .03281996, .0336072, .03328383, .0361146428)
selected = (.03461313, .03472322, .03366856, .03697286, .04134231)
reported = (.110835423, .049779174, .057990735, .001825837, .251015772)


def main():
    assert len(sequences) == len(original) == len(deblurred) == len(joint) == 11
    print('Gjerde 等，表 1，单条序列等权。')
    for name, row in [('SalientDSO', original), ('SalientDSO Deblur', deblurred),
                      ('Ours eq. 6', joint)]:
        print(f'{name:20s} {mean(row):.6f} m')
    better = [n for n, a, b in zip(sequences,original,deblurred) if b < a]
    worse = [n for n, a, b in zip(sequences,original,deblurred) if b > a]
    print('仅去模糊，误差下降', len(better), *better)
    print('仅去模糊，误差上升', len(worse), *worse)
    assert (len(better),len(worse)) == (6,5)
    assert [round(mean(r),3) for r in (original,deblurred,joint)] == [.303,.295,.260]

    assert len(baseline) == len(selected) == len(reported) == 5
    delta = [y / x - 1 for x,y in zip(baseline,selected)]
    print('Yang，表 5.4，跟踪耗时相对增加量。')
    for i, (x,y) in enumerate(zip(delta,reported),1):
        print(f'corridor{i}    由两列时间计算 {x:7.3%}    原表末列 {y:7.3%}')
    print(f'逐序列相对增幅均值 {mean(delta):.3%}')
    print(f'原表末列均值 {mean(reported):.3%}')
    print(f'平均时间之比减一 {mean(selected)/mean(baseline)-1:.3%}')
    assert round(100 * mean(delta),1) == 7.3
    assert round(100 * mean(reported),1) == 9.4


if __name__ == '__main__':
    main()
