# 无硫主量分异严格路径与 Quickstart 回归

当前开发工作区在 v1.2.0-dev.2 之后采用纯 CI 无核边界（方案 B）。适用于无硫 Fe–Ni–Si–O、固定氧化物价态和 Rubie FeO 活度。Quickstart 03、06、08 在有金属参与时沿用修复后的无硫求解器。含硫模型与正式科学参数库未引入此假设。本地标签 pre-equilibrium-fix-e14fbdb 保存修复前的求解器和历史表。

## 纯 CI 与无金属输入

- 03 按 M1.4.14 Quickstart 候选 β 将各端元的 Mg=1 向量换算为每千克完整天体的摩尔库存。要求 CI 比例严格为 1，EF、EC、OC 各自的比例与来源质量严格为零，CI 来源质量与天体质量相对误差不超过 1e−12。只有原始 Fe、Ni、Si、O 金属库存均为零且还原余量为守恒零时才直接继承氧化物。检查显式主量质量不超过完整质量。其他天体继续按混合库存求解。
- 06 只有撞击体原核完全为空、参与池无金属且还原余量有零来源证明时才直接加入地幔。保留目标核，保留来料来源和质量。后续允许再平衡。原始行 5641 的无核靶体 6291 接收含金属的 5342 后正常成核。旧表中的富 Ni 纯 CI 初始库存须先由 03 重新生成。
- 无金属输入时，诊断记录 no_metal_input=True、phase=silicate_only，未调用分配系数或求根，params、result、target_kd、IW、残差及下界均不适用。碰撞的 phase 仅描述局部参与池。已有金属参与后若发生消相，仍需 Issue 1C 的完整证书，此时 no_metal_input=False。
- 物理依据见 [Rubie et al. 2015 作者稿第 22 页](https://arxiv.org/pdf/1410.3509#page=22)、[Dale et al. 2025 表 2 及表注](https://www.oca.eu/images/LAGRANGE/pages_perso/morby/1-s2.0-S0012821X25001335-main.pdf#page=3) 和 [Kong et al. 2026 附录 A](https://doi.org/10.1051/0004-6361/202659434)。直接混幔是开发边界假设，未由全局热力学稳定性计算证明。无新增水、硫或挥发演化模型。

## 运行与审核

从软件库根目录运行。需要安装当前开发版或将 src 加入 PYTHONPATH。

```python
import accrediff as ad
run = ad.run_strict_quickstart("examples/quickstart/Tables")
d = run.diagnostics
print(d.groupby(["stage", "phase", "no_metal_input"]).size())
print(d[d.phase == "silicate_only"][["sheet", "row", "target_id", "impactor_id", "lower_bound"]])
```

严格入口重建 03 组成，使用 03 已存身份、质量、比例及温压，使用 05 的碰撞历史计算 06。结果仅在内存中，run.initial、run.events、run.diagnostics 分别保存初始状态、分表历史和逐次诊断。row 从零开始，原始碰撞行号按 M1.7.1_events.csv 映射。单次计算沿用 ForwardKDOSolver(p).solve_x_for_KD_O(target)。附加参数 conserved_zero=True 仅用于已证实的守恒零。旧版网格及裁剪参数保留调用兼容性，不能放宽回代条件。06 需要新版 03 的两列守恒记录。

08 在三条目标历史中对无核初始态与无金属输入碰撞直接继承非核库存，保留目标核和旁路。九元素开发模型、外推范围和氧预算见 [Quickstart 说明](../../examples/quickstart/README.md)。Ru 继续采用 Laurenz 开发情景。

## 物理范围和数值判据

- Issue 1A。以总 Fe 无量纲化，求金属 Fe 份额。按金属相内 Fe 和 O 摩尔分数计算氧交换，不截断分母。两相需各组成严格为正。未覆盖无 Ni 或无 Si 的简化体系。
- Issue 1B。端元贡献均非负且金属 O 初值为零时，从各有效来源的金属库存判断是否守恒零。按全体质量基准的 mol/kg 组成乘以地球质量单位的质量传递库存，局部还原余量为撞击体库存乘核参与率，目标原核与其余撞击核旁路。CSV 使用 round_trip。单次调用只有上游守恒记录确证严格为零才能传 conserved_zero=True。对完全氧化氧库存 8 个浮点间距内、对应零余量问题有无根证明但无零来源证明的输入，保守拒算。此数值保护不改变输入，不授权单相。
- Issue 1C。按研究者批准的限定规则，仅严格守恒零且下界严格高于目标时，局部 Fe、Ni、Si 全部进入 FeO、NiO、SiO₂，局部金属为零。保留旁路库存、实际温压和诊断用目标值。silicate_only 的实际 KD、残差、IW 均无定义。常规求根失败不触发单相。[Rubie 等 2015 §2.2.2 第 93 页](https://www.bgi.uni-bayreuth.de/press-releases/recent/Rubie%20et%20al%202015%20Icarus.pdf#page=5) 描述了将极富氧的液体归为氧化物并加入硅酸盐的情形。此处定量判据为项目闭合假设，不能证明热力学相稳定性。
- 证书。设 Fe 总量为 1，x 为 FeO，R=b/a，T=c/a，a、b、c 为金属 Fe、Ni、Si。由 Si 交换得 xT ≤ W，其中 W²=KD_Si·Si_total·L_max/3。零还原余量给出金属氧摩尔分数 ≥1/2。在 x 的 16 个子区间分别上界 R、下界硅酸盐总量 L，使用有理数和上舍入的 W，取全域最小下界。细节见 [求解器](../../src/accrediff/strict_equilibrium.py) 的 _bound。
- Issue 2。方案 C 直接计算金属 Ni、Si、O。Si 使用等价的非负项判别式与按符号选取的稳定根，避免大数相减恢复微量金属。
- Issue 3。Brent 搜索后使用 60 位十进制局部细化，默认 64 次求值预算。检查份额变化 ≤1e−12，在返回量上独立检查原始 Ni、Si、O 相对残差与各元素相对守恒误差 ≤1e−12。非物理或未收敛时抛出 EquilibriumError。未证明任意输入根的唯一性。

## 方案 B 回归快照

| 阶段 | 两相 | 无金属输入 | 最大氧交换相对残差（两相） | 局部最大相对守恒误差 |
|---|---:|---:|---:|---:|
| 03 | 973 | 271 | 1.00e−13 以内 | 2.29e−16 以内 |
| 06 | 251 | 13 | 8.18e−14 以内 | 2.44e−16 以内 |

合并最大相对守恒误差 3.73e−16 以内。直接混幔事件按原始行号分别为 4189 的 5267、5409、5538、5602，2768 的 5271、5290、5430、5479、5551、5770、5780，以及 4755 的 5277、5529。原六个无正根案例的历史输入继续在 tests/test_strict_equilibrium.py 独立验证获证单相规则。

## 历史回归快照（v1.2.0-dev.2，纯 CI 无核及 KE 精度更新之前）

| 阶段 | 两相 | 单相 | 最大氧交换相对残差（两相） | 局部最大相对守恒误差 |
|---|---:|---:|---:|---:|
| 03 | 1244 | 0 | 9.84e−14 | 2.14e−16 |
| 06 | 258 | 6 | 7.93e−14 | 2.32e−16 |

271 个初始零余量天体均保留两相。13 次零余量碰撞中 7 次仍有两相解。单相原始行号分别为 4189 的 5267、2768 的 5551、5770、5780 和 4755 的 5277、5529。合并后最大相对守恒误差 3.40e−16 以内。相对历史 06 终态十组分的最大相对差分别为 2.327e−6、7.007e−5、6.010e−4，分母为旧版对应组分。它们是算法结果差异，不代表真实行星预测误差。

独立审核在 1502 个两相案例中用 75 位十进制、原始 SiO₂ 二次方程与双初值复算。相对各元素总量的最大组分差为 2.92e−16。全 1508 组缩放 1e−6、10、1000 倍相态一致，最大份额差 3.51e−16。01–07 在临时目录重放，六张表均匹配当前开发基准。

```sh
python -m pytest -q tests/test_strict_equilibrium.py tests/test_strict_quickstart.py
python -m pytest -q tests
PYTHONPATH=src python tools/check_quickstart.py
```

### 历史数据和源码 SHA-256

```text
f6ba740dffa8e0e5ce16bf24c9fa07cf15c346d67f8dec120e205ce52716bcb2  Meteorites_composition.csv
0ef29246031661f253035e9aca1de20bd6ae3291be62e6005fae17669c02b36d  03_embryo_bulk_composition.csv
7cbc72c0e5a28b8575ec54eefb7b459be3fad4e9f9a8a7066b321a74a16c9fe0  05_impact_events.xlsx
e64ad5168f5fa6a5e7ac1f7bc579108b428f3b05bbdabc4691d4d0ca7683d98b  06_differentiation.xlsx
a31f9882155ee899760bcaa1c50a1af9f6be33398c3a7e0a6c8536b7acbe28b4  strict_equilibrium.py
9f59b4ad7f3ebf49e91840b74889730dc5c14e1c74d0c04257293afe33e94525  strict_quickstart.py
```
