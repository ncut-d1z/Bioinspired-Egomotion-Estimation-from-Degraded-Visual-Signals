# @@TITLE@@

*@@ENGLISH@@*

[投稿版](main.tex) · [开题版](opening.tex) · [中英文摘要](sections/abstract.tex) · [分类框架图](sections/framework.tex) · [方法对照表](sections/comparison.tex) · [扩张与航向](#从扩张检测到航向估计) · [核心文献精读表](#core) · [参考文献总表](#all) · [源码核查](#code) · [编译与维护](#build)

**看不清场景细节时，还能估计自己的运动吗？** 人能借助模糊视野行走，昆虫能用局部运动线索调速和避障。把这一现象转化为单目视觉问题，需要明确相机能获得什么信息，以及算法要输出什么。本文以相邻两帧的相对旋转和有向平移方向为目标，逐一考察省去清晰图像复原、完整二维光流和长期场景结构各需付出的代价。纯旋转时，平移方向没有定义。

## 术语约定

| 术语 | 本文含义 | 文献依据 |
|---|---|---|
| 光流（optic flow） | 在自运动知觉中，指由观察者自身运动产生、又为感知自运动提供线索的整体视觉运动模式。在图像测量中，关注亮度图案的表观运动。 | [Niehorster](https://doi.org/10.1177/20416695211055766)，文献 @@ref:h28@@。Horn 和 Schunck，文献 @@ref:f29@@ |
| 运动场（motion field） | 可见场景点在像平面上的瞬时投影速度分布，由相对运动与场景几何决定。 | Verri 和 Poggio，文献 @@ref:f44@@。Baker 等，文献 @@ref:f34@@ |
| 光流场（flow field） | 按位置排列的光流向量。瞬时模型用速度，两帧匹配用指定时间间隔内的位移。 | Fermüller 和 Aloimonos，文献 @@ref:g24@@。RAFT，文献 @@ref:f32@@ |
| 法向光流（normal flow） | 光流沿等亮度线法向的投影。本文以沿亮度增加方向为正的标量表示。 | Barranco 等，文献 @@ref:g16@@ |

原论文中的 *optic flow field* 与 *optical flow field* 都可译为光流场。Fermüller 和 Aloimonos 在第 7–8 页并用两种写法。Ma 等将球面像点速度称为光流（文献 @@ref:g03@@，第 76 页），而亮度图案的表观运动可能偏离这一几何预测。[成像模型](sections/imaging.tex)给出静止边缘的例子。调焦时即使运动场为零，等亮度线仍可能移动。

## 从扩张检测到航向估计

**看到景物向外扩张，能否判断自己朝哪里走？** [图 3 的纯平移反例](sections/geometry.tex)将这个问题分成检测扩张、定位扩张中心和恢复运动参数三个步骤。[成像分析](sections/imaging.tex)与[评测方案](sections/proposal.tex)分别讨论偏差的来源与检验方法。

| 证据及位置 | 可以得到的结论 | 适用边界 |
|---|---|---|
| 原文推导 · Verri 和 Poggio @@ref:f44@@，期刊第 491 页式（2.1.3）至（2.1.5），第 493 页式（3.1.8） | 在亮度梯度非零处，沿场景点投影轨迹的亮度全导数为零，当且仅当法向光流与运动场的法向分量一致。 | 单点的一阶亮度约束仍缺少切向分量。第 494 页的自转球说明，清晰图像也可能缺失运动线索。 |
| 原文的条件性论证与猜想 · @@ref:f44@@，第 IV、V 节及附录 B | 在固定时刻比较光滑向量场的零点数目、类型和位置。双曲零点的局部类型在足够小的连续可微扰动下保持。 | 第 496 页把生物检测器能否保留这些性质列为猜想。靠近运动边界时，平滑也可能改变零点结构。 |
| 后续理论 · Poggio 等 @@ref:g33@@，式（1）和（2） | 沿闭合曲线测量通量和环量，可分别得到区域内的散度积分和旋度积分。 | 边界外法向与图像梯度方向可能不同。仿射场的区域通量无法定位扩张中心。 |
| 后续实验 · Fermüller 和 Aloimonos @@ref:g34@@，图 5、注 2，另见同组工作 @@ref:g24@@ | 法向光流符号可缩小平移方向和转轴的候选范围。车载示例中两块区域都包含真值。 | 97% 是模板内像素拟合比例的阈值。符号本身不能确定角速度大小。两篇论文不计作两次独立验证。 |
| 后续实验 · Barranco 等 @@ref:g16@@，作者预印本表 1 | KITTI 00–10 的平均平移方向角误差在结构精化后从 1.8225° 降至 1.5340°，同表旋转端点误差上升。 | 作者先插帧以缩小像素位移。这一对照未检验原始模糊帧对上的收益。 |
| 本文推导 · 投稿版第 5.2 节，图 3 | 等深平面正向纯平移时，速度加倍保持航向。若将中心横移 0.10 个归一化坐标单位，扩张源类型与通量不变，航向却偏移约 5.71°。 | 解析反例只比较两种误差的排序。存在未分离的旋转时，总运动场的零点一般不对应平移方向。 |
| 本文推导 · 投稿版第 5.2 节，固定失焦下的扩张中心 | 忽略噪声、曝光积分和边界效应，设等深平面上的扩张率为 $a$、高斯核方差为 $s$，则沿投影轨迹的亮度全导数为 $(\dot{s}/2-as)\Delta B$。 | 即使核固定，若真实中心处的梯度和拉普拉斯响应均非零，那里也可能测得非零法向光流。该式不适用于任意点扩散函数。 |
| 待验证假设 · 投稿版第 6.4 节 | 随固定失焦增强，航向误差可能先超过容限，扩张检出率随后才降至下限。 | 固定误报率与覆盖率，预先规定阈值。若同时越界或检测先失效，则不支持预测。时变失焦、运动模糊和低照度另测。 |

[图 3 与扩张残差复算脚本](tools/check_expansion.py)用 12 个圆周采样点核对速度、通量与航向，并对合成纹理做高斯卷积和有限差分。该检查验证解析算例的数值一致性，未在真实相机上验证检测与定位的失效次序。

**版本说明**　文献 @@ref:f44@@ 的页码和式号均据 [1989 年 IEEE 期刊全文](https://doi.org/10.1109/34.24781)核对。两张文献表末列提供的是同名的 1986 年 MIT 报告 AIM-917，文献 @@ref:g33@@ 的参考文献第 15 条也指向这个早期版本。原文第 IV 节另引[同期关于奇点与运动参数的研究](https://doi.org/10.1364/JOSAA.6.000698)，该研究还利用奇点局部结构的时间演化。

## 两个版本

- **[投稿版](main.tex)** 以中英文摘要和关键词开篇，共七节。正文内含三幅矢量图和七张三线表，公开实现的证据链接直接写入论文。采用通用中文单栏综述体例，未指定投稿期刊或会议。
- **[开题版](opening.tex)** 保留学术型硕士封面、引言和主体结构。两个入口共享正文、图表与文后书目，分别控制层级、引文样式与研究方案的语气。

[全篇框架图与符号表](sections/framework.tex)区分生物启发、成像退化与几何求解。[代表性方法对照表](sections/comparison.tex)记录输入模态、退化或假设、清晰复原、稠密光流或位移场、时间窗、地图和运动自由度。完整二维速度与稠密覆盖是两个维度。稀疏 LK 也可以提供每点的二维位移。

## 阅读路线

| 问题 | 正文 | 建议先看 |
|---|---|---|
| 低视力条件下，场景辨认、航向知觉和行走表现为何会有差别？ | [引言](sections/introduction.tex) · [人类视觉](sections/human.tex) | 文献 @@ref:h01@@、@@ref:h03@@、@@ref:h29@@、@@ref:h06@@ |
| 从局部方向选择到宽场神经元，哪些机制能用来估计自运动？ | [昆虫视觉与仿生计算](sections/biology.tex) | 文献 @@ref:b30@@、@@ref:b01@@、@@ref:b13@@、@@ref:b10@@、@@ref:b36@@ |
| 调焦时，同一条静止边缘的两侧为什么会测得方向相反的法向光流？KLT、ORB 和 SIFT 分别在哪一步丢失信息？ | [成像模型与阶跃边缘图](sections/imaging.tex) · [局部特征与光流](sections/features.tex) | 文献 @@ref:d03@@、@@ref:f03@@、@@ref:f16@@、@@ref:f24@@、@@ref:f28@@ |
| 图像复原、模糊均衡和曝光建模分别对定位有什么帮助？ | [模糊与里程计](sections/blur.tex) | 文献 @@ref:d10@@、@@ref:d28@@、@@ref:d23@@、@@ref:d39@@ |
| 光流与运动场不一致时，还能从扩张和方向符号推断什么？ | [定性结构与航向反例](sections/geometry.tex) | 文献 @@ref:f44@@、@@ref:g33@@、@@ref:g34@@、@@ref:g24@@ |
| 只保留沿梯度方向的速度，正深度能否保证解唯一？哪些场景只能输出旋转？ | [运动几何](sections/geometry.tex) · [研究缺口](sections/gaps.tex) | 文献 @@ref:g19@@、@@ref:g03@@、@@ref:g14@@、@@ref:g16@@、@@ref:g22@@ |
| 如何在相同帧对上比较精度、有效输出率与计算成本？ | [统一评测协议](sections/proposal.tex) · [总结](sections/conclusion.tex) | 文献 @@ref:g25@@、@@ref:g31@@ |

**建议从 Orchard 与 Etienne-Cummings 的 [Bioinspired Visual Motion Estimation](https://doi.org/10.1109/JPROC.2014.2346763) 开始。** 这篇综述比较了延迟相关、方向抑制与时空能量模型，并追溯了相应的传感器实现（[开放稿](https://arxiv.org/pdf/1511.00096)）。阅读时先记录每种检测器实际输出的量，再读文献 @@ref:b13@@ 的神经群体解码和文献 @@ref:b36@@ 的匹配滤波。局部方向选择性与单目相机五自由度恢复之间，还要检验跨视场汇聚、深度约束和退化下的可辨识性。

## 文献范围与证据

截至 2026 年 12 月 30 日，本叙述性综述收录 **@@N@@ 篇**，其中 **@@CORE@@ 篇**列入精读表。人类知觉与多感官整合、昆虫视觉、仿生计算三个方向共 **@@BIO@@ 篇**。其中第一类也收录了用于解释感知机制的灵长类神经生理研究。按正式卷年或预印本首发年份计，2022—2026 年有 **@@RECENT@@ 篇**，全部条目中有 **@@E@@ 篇**以外文题名著录。投稿版各节源文件含 **@@HAN@@ 个汉字**，包括中文摘要、小标题、图注和表格，不含封面与文后书目。

| 研究方向（每篇只计入主类） | 篇数 | 2022—2026 年 |
|---|---:|---:|
@@COUNTS@@
| **合计** | **@@N@@** | **@@RECENT@@** |

检索围绕模糊视野与航向判断、昆虫宽场运动神经元、局部特征抗退化性、失焦与曝光积分、法向光流及自运动估计展开。通过出版方、PubMed、Europe PMC、CVF、arXiv 和机构库查找文献并追溯引文。优先比较同一研究中控制了输入、后端和评价单位的实验。正文区分原文实验、本文推导和拟验证的假设。书目收录量不代表全文精读量。

### 文献版本核查

同一工作的预印本和正式版本合并记载，Yang 的 EID-SLAM 工作按博士论文第 5 章收录一次。以下四项于 2026 年 12 月 30 日复核。前三项在 arXiv 和 DBLP 中均查到预印本记录，未核实同篇正式出版物。版本日期与首次发布年份分别保留。预印本 DOI 识别的是 arXiv 记录，不能据此判断同行评审状态。

| 文献与引用键 | 所引版本与日期 | 核查依据 |
|---|---|---|
| @@ref:f43@@ · SSMB (`f43`) | [2608.27181v1](https://arxiv.org/abs/2608.27181v1)，2026-08-27 | [DBLP](https://dblp.org/rec/journals/corr/abs-2608-27181) |
| @@ref:g30@@ · pySLAM (`g30`) | [2502.11955v4](https://arxiv.org/abs/2502.11955v4)，2026-11-29，2025 年首发 | [DBLP](https://dblp.org/rec/journals/corr/abs-2502-11955) · [作者目录](https://www.luigifreda.com/publications/) |
| @@ref:g32@@ · 空间变化模糊核估计 (`g32`) | [2102.01026v2](https://arxiv.org/abs/2102.01026v2)，2021-04-26 | [DBLP](https://dblp.org/rec/journals/corr/abs-2102-01026) · [作者目录](https://www.upf.edu/web/patricia-vitoria/publications) |
| @@ref:g17@@ · 事件惯性法向光流 (`g17`) | 2026-11-18 在线发表，正式著录为 *Computer Vision and Image Understanding*, 2027, 274, 105008 | [出版方](https://www.sciencedirect.com/science/article/pii/S1077314226003759) · [Crossref](https://api.crossref.org/works/10.1016/j.cviu.2026.105008) |

跨年条目按卷期计年，未计入 2022—2026 年统计。文后预印本题名链接到所引版本，总表 PDF 入口可能随 arXiv 更新。

### 全文获取

两表共用文后书目编号。**@@DOI@@ 篇附 DOI，@@PDF@@ 篇附 PDF 入口**。未确认的 DOI 标为“未核实”，每个题名均链接到书目或出版记录。

| 末列标记 | 篇数 | 访问情况 |
|---|---:|---|
| PDF | @@TESTED@@ | 请求返回 PDF 文件头。部分是作者稿，页码和终版可能不同。 |
| PDF 入口 | @@RESTRICTED@@ | 有文献库、作者或出版方提供的 PDF 地址，检查时未取得 PDF 文件头。可能需登录、订阅或手动验证。 |
| 阅读器、出版页等 | @@NOFILE@@ | 未核实下载直链，保留 IEEE 阅读器、期刊下载区或出版页入口。 |

链接检测记录截至 2026 年 12 月 30 日。文件头检查只验证响应类型，不能保证其他网络环境可下载，也不能代替全文审读。

### 两组可复算的原表数据

- [Gjerde 等，表 1](https://doi.org/10.1145/3653946.3653970)的 11 条 EuRoC 序列中，只做去模糊时有 6 条误差下降、5 条上升。序列等权的平均轨迹误差从 0.303 m 降至 0.295 m。再按式（5）或式（6）改变采样后，均值分别为 0.262 m 和 0.260 m。仅去模糊与再叠加式（6）两步的逐序列平均降幅为 7.55 mm 和 35.00 mm，中位降幅为 8 mm 和 5 mm。原表缺少仅改采样、仍用原图跟踪的一组。
- [Yang，第 5 章表 5.4](https://doi.org/10.48730/7ahz-s343)的五条序列中，由两列跟踪时间逐行求相对增幅再平均为 7.30%，直接平均表中末列为 9.43%。原表两种计算结果不一致，须有原始计时记录才能进一步判断。

[复算脚本](tools/check_tables.py)包含上述表格所用数值，仅复算已刊结果，未重新运行里程计算法。

<a id="code"></a>

## 公开实现的源码核查

以下链接固定到相应提交，结论限于所列路径和触发条件。能否提高精度还需同一数据、同一后端的对照实验。

| 系统 | 实现位置 | 代码能确认的行为 |
|---|---|---|
| OpenVINS | [输入预处理](https://github.com/rpng/open_vins/blob/69488123ed9362dd44b6f28e7f4680abbff1442b/ov_core/src/track/TrackKLT.cpp#L56-L64) · [金字塔 LK](https://github.com/rpng/open_vins/blob/69488123ed9362dd44b6f28e7f4680abbff1442b/ov_core/src/track/TrackKLT.cpp#L858) | 根据配置执行直方图均衡或 CLAHE，再进入跟踪。对比度增强本身不能判定模糊成因。 |
| ORB-SLAM3 | [实际调用](https://github.com/UZ-SLAMLab/ORB_SLAM3/blob/4452a3c4ab75b1cde34e5505a36ec3f9edcdc4c4/src/ORBextractor.cc#L1100-L1101) · [FAST 阈值回退](https://github.com/UZ-SLAMLab/ORB_SLAM3/blob/4452a3c4ab75b1cde34e5505a36ec3f9edcdc4c4/src/ORBextractor.cc#L843-L846) · [计算描述子前的平滑](https://github.com/UZ-SLAMLab/ORB_SLAM3/blob/4452a3c4ab75b1cde34e5505a36ec3f9edcdc4c4/src/ORBextractor.cc#L1133) | `ComputeKeyPointsOctTree` 在当前网格未检出角点时降低阈值。后续高斯滤波作用于描述子输入，没有反演失焦或拖影。 |
| pySLAM | [Python 跟踪器中的检测](https://github.com/luigifreda/pyslam/blob/f3c7c34558245f8bb5fa9e75101ec11f024ff9b2/pyslam/slam/tracking.py#L1134-L1140) · [匹配不足时的分支](https://github.com/luigifreda/pyslam/blob/f3c7c34558245f8bb5fa9e75101ec11f024ff9b2/pyslam/slam/tracking.py#L551-L561) | 可用拉普拉斯方差标记模糊。两帧均非关键帧、至少一帧模糊且匹配不足时，可尝试用单应矩阵筛选内点。 |
| 第三方 orbslam3-deblur | [项目说明](https://github.com/sacrover/orbslam3-deblur/blob/8164a494501b9fbed4372a5843c77f71dbb931ee/README.md#L3-L23) | 作者说明按局部模糊核筛选关键点。这是独立扩展，单列于官方实现之外。 |

<a id="build"></a>

## 编译与维护

在仓库根目录使用含 `ctex`、`pgf`（TikZ）、`booktabs`、`tabularx`、`amsthm`、`placeins` 和 `cite` 的 TeX Live 编译。文后书目已生成，无需 BibTeX。以下命令分别生成投稿版和开题版。

```sh
latexmk -xelatex -interaction=nonstopmode -halt-on-error main.tex
latexmk -xelatex -interaction=nonstopmode -halt-on-error opening.tex
```

也可以用 `tectonic --keep-intermediates main.tex` 和 `tectonic --keep-intermediates opening.tex`。首次运行可能下载宏包。两版各自生成同名的 PDF 和辅助文件。缺少宋体或黑体时会选用 Noto CJK 或 Fandol 字体，分页可能改变。

中英文标题在 [main.tex](main.tex) 中统一设置。脚本从正文入口读取标题并更新本页，PDF 元数据与正文共用中文标题和关键词。投稿版使用行内顺序编码，开题版使用上标顺序编码。书目采用中文数值引文体例，按文献类型区分期刊、会议、报告、学位论文及预印本。标题可点击。选定目标刊会后，可在 [main.tex](main.tex) 的导言区调整引用外观，在 [书目生成函数](tools/sync.py) 调整著录标点，无需修改正文引用键。

开题版保留小二号黑体题目、四号宋体加粗一级标题、小四号宋体加粗二三级标题和小四号宋体单倍行距正文。封面字段留空。可在 Git 已忽略的 `personal.tex` 中用 `\renewcommand{\studentName}{…}` 等命令设置个人信息，或写入 `\coverfalse` 隐藏封面。投稿版不读取该文件。

[文献数据](literature.json)保存书目信息、研究方向、引用目的和精读问题。增删文献时同时改动数据和正文中的 `\cite{...}`，README 说明文字在[模板](tools/README.in.md)中维护。[同步脚本](tools/sync.py)使用 Python 3.9 及以上版本的标准库，按正文首次引用顺序生成 [references.tex](references.tex) 与本页两张文献表，并检查重复题名、重复 DOI、缺失条目、未引用条目及正文中缺少引用的图表。论文与本页区分“运动场”和“光流场”，保留“法向光流”全称。同步脚本检查两个 LaTeX 入口、各节正文和生成的书目与 README，遇到旧称或简称时报告文件名。英文文献题名保留原拼写。

```sh
python3 tools/sync.py
python3 tools/sync.py --check
# 编译后还可核对实际生成的引用编号
python3 tools/sync.py --check --aux main.aux opening.aux
python3 tools/check_tables.py
python3 tools/check_expansion.py
```

<a id="core"></a>

## 核心文献精读表

共 @@CORE@@ 篇，按建议阅读顺序排列。序号沿用[总表](#all)，第五列给出回到原文时最值得核查的问题。

@@PRECISION@@

[回到阅读路线](#阅读路线) · [进入总表](#all)

<a id="all"></a>

## 参考文献总表

共 @@N@@ 篇，按正文首次引用排序。第五列说明所属领域和该文献在综述中的具体作用。[返回精读表](#core)

@@ALL@@

[回到阅读路线](#阅读路线) · [返回精读表](#core)
