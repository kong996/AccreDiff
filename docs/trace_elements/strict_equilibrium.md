# 无硫主量分异严格路径与 Quickstart 回归

开发基线为 e14fbdb 上的工作区修改，未发布。适用于无硫 Fe–Ni–Si–O、固定氧化物价态、Rubie FeO 活度。本地标签 pre-equilibrium-fix-e14fbdb 保存原求解器和历史基准表。当前 03、06、08 共用修复后的默认求解器。含硫模块只更新无硫初值估算，未引入单相规则。Phase 3 资格不变。

## 运行与审核

从软件库根目录运行。需要安装当前开发版或将 src 加入 PYTHONPATH。

```python
import accrediff as ad
run = ad.run_strict_quickstart("examples/quickstart/Tables")
d = run.diagnostics
print(d.groupby(["stage", "phase"]).size())
print(d[d.phase == "silicate_only"][["sheet", "row", "target_id", "impactor_id", "lower_bound"]])
```

严格入口重建 03 组成，使用 03 已存身份、质量、比例及温压，使用 05 的碰撞历史计算 06。结果仅在内存中，run.initial、run.events、run.diagnostics 分别保存初始状态、分表历史和逐次诊断。row 从零开始，原始碰撞行号按 M1.7.1_events.csv 映射。单次计算沿用 ForwardKDOSolver(p).solve_x_for_KD_O(target)。附加参数 conserved_zero=True 仅用于已证实的守恒零。旧版网格及裁剪参数保留调用兼容性，不能放宽回代条件。06 需要新版 03 的两列守恒记录。03、06、07 开发表和内置数据包已同步，Notebook 保存的输出仍为历史结果。

08 仅在同一已获证的单相事件中将参与 Co 全部计入硅酸盐，沿用预留氧并保留旁路库存，Co 分配系数无定义。压力越界与库存检查仍生效。4189 终态地幔 Ni、Co 分别为 1666.820744 和 91.110111 ppm，仅供开发回归。2768 和 4755 的 Co 仍因压力越界阻断。

## 物理范围和数值判据

- Issue 1A。以总 Fe 无量纲化，求金属 Fe 份额。按金属相内 Fe 和 O 摩尔分数计算氧交换，不截断分母。两相需各组成严格为正。未覆盖无 Ni 或无 Si 的简化体系。
- Issue 1B。端元贡献均非负且金属 O 初值为零时，从各有效来源的金属库存判断是否守恒零。按原 Quickstart 的归一化组成乘以地球质量单位的质量传递库存，局部还原余量为撞击体库存乘核参与率，目标原核与其余撞击核旁路。CSV 使用 round_trip。单次调用只有上游守恒记录确证严格为零才能传 conserved_zero=True。对完全氧化氧库存 8 个浮点间距内、对应零余量问题有无根证明但无零来源证明的输入，保守拒算。此数值保护不改变输入，不授权单相。
- Issue 1C。按研究者批准的限定规则，仅严格守恒零且下界严格高于目标时，局部 Fe、Ni、Si 全部进入 FeO、NiO、SiO₂，局部金属为零。保留旁路库存、实际温压和诊断用目标值。silicate_only 的实际 KD、残差、IW 均无定义。常规求根失败不触发单相。[Rubie 等 2015 §2.2.2 第 93 页](https://www.bgi.uni-bayreuth.de/press-releases/recent/Rubie%20et%20al%202015%20Icarus.pdf#page=5) 描述了将极富氧的液体归为氧化物并加入硅酸盐的情形。此处定量判据为项目闭合假设，不能证明热力学相稳定性。
- 证书。设 Fe 总量为 1，x 为 FeO，R=b/a，T=c/a，a、b、c 为金属 Fe、Ni、Si。由 Si 交换得 xT ≤ W，其中 W²=KD_Si·Si_total·L_max/3。零还原余量给出金属氧摩尔分数 ≥1/2。在 x 的 16 个子区间分别上界 R、下界硅酸盐总量 L，使用有理数和上舍入的 W，取全域最小下界。细节见 [求解器](../../src/accrediff/strict_equilibrium.py) 的 _bound。
- Issue 2。方案 C 直接计算金属 Ni、Si、O。Si 使用等价的非负项判别式与按符号选取的稳定根，避免大数相减恢复微量金属。
- Issue 3。Brent 搜索后使用 60 位十进制局部细化，默认 64 次求值预算。检查份额变化 ≤1e−12，在返回量上独立检查原始 Ni、Si、O 相对残差与各元素相对守恒误差 ≤1e−12。非物理或未收敛时抛出 EquilibriumError。未证明任意输入根的唯一性。

## 回归快照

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

### 本轮数据和源码 SHA-256

```text
f6ba740dffa8e0e5ce16bf24c9fa07cf15c346d67f8dec120e205ce52716bcb2  Meteorites_composition.csv
0ef29246031661f253035e9aca1de20bd6ae3291be62e6005fae17669c02b36d  03_embryo_bulk_composition.csv
7cbc72c0e5a28b8575ec54eefb7b459be3fad4e9f9a8a7066b321a74a16c9fe0  05_impact_events.xlsx
e64ad5168f5fa6a5e7ac1f7bc579108b428f3b05bbdabc4691d4d0ca7683d98b  06_differentiation.xlsx
a31f9882155ee899760bcaa1c50a1af9f6be33398c3a7e0a6c8536b7acbe28b4  strict_equilibrium.py
9f59b4ad7f3ebf49e91840b74889730dc5c14e1c74d0c04257293afe33e94525  strict_quickstart.py
```
