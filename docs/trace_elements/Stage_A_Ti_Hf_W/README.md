# Stage A 第三批 Ti–Hf–W｜整体审核通过

TE-design-1.0，基于 feature/trace-elements 385562d 工作区。承接 [M1.3 专项](../M1.3_literature_review/references/TiHfW.md)、[分母与 S4](../M1.5_partitioning/M1.5.1_S4_modes_sources.md) 和 [M1.9](../M1.9_validation/M1.9_acceptance.md)。提交算法和敏感性验证，未批准生产分配参数、统一亲石近似或 Level A 资格。

## 1 可复现入口

根目录使用 editable 安装。第三批开关与 Mo–Ru 开关互斥。输出到独立目录，重复执行会替换同名结果。

```sh
.integration/bin/python -I tools/replay_nico.py --development --ti-hf-w --output .cache/tihfw/repeat
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```

[清单](manifest.csv)记录 35 个文件散列。[汇总](summary.csv)和六张明细表连同清单共八张 CSV，两次运行逐字节一致。第一、二批既有事件、来源和汇总 CSV 均逐字节复现。版本清单因新增代码而变化，保留历史原件。未改动主量模型、原始 Notebook 或参数文件。

## 2 亲石假设的适用范围

[计算模块](../../../src/accrediff/trace_elements/lithophile.py)从 1597 个原始天体读取质量，以 Quickstart 整体元素 g/kg 换算 mol。Ti、Hf、W 均已在原账本中占位。14 个试验取自[表观摩尔分数比](../M1.3_literature_review/assessments/TiHf_S4.csv)，每次仅改变一个元素，另一元素 D=0。D 沿整条树固定，是人为敏感性试验，未对分配模型进行域外求值。8 个 Ti 点均非零碳硫组合，Hf 仅 X4-2、X17、X7 同时满足表列 C=S=0。保留原始行号和检测限不确定性。通过个数不代表适用概率。

每个原始来源分别拆分靶幔 v、来袭核 u 和全部来袭幔，靶核及未参与量旁路。初始化及参与区入核份额 p=D M/(S+D M)。硅酸盐采用单阳离子基准，Al₂O₃ 计两份。两相和逐来源检查，按每 mol 幔 Ti 或 Hf 结合 2 mol 氧记录净交换。氧由既有储备划拨，转入核的元素释放氧，释放量保留在被动库。W 保持原有占位。仅完整合并。事件表的 *_D0_ppm 分母为整体硅酸盐质量，W_bulk_ppm 分母为整星物理质量。

- D0_vs_finite_fixed 使用每次主量局部原生 M₀/S₀。三颗均计算，此项只作诊断。
- D0_vs_finite_scaled 仅 4189。以第一批非 Ni 主量比例及物理 Ni 重建参与主量质量，除以局部原生组分总质量得共同摩尔换算尺度；加入同次参与 Co 两相及 Ti、Hf，按统一状态迭代 M、S，比值变化 ≤10⁻¹⁰ dex 且份额差 ≤10⁻¹²，最多实测 3 步。调整主量外核幔占位及硫可行区间。使用的绝对质量映射仍属近似。2768、4755 的 Co 依赖已受阻，留空该项及联算容量验收。
- fixed_vs_scaled 比较相同有限 D 两种分母。4189 共 42 项快照对照全部满足误差预算。最大库存相对偏差 3.83×10⁻⁵，最大保留率绝对差 5.36×10⁻⁵ 以内。不能据此证明固定分母对其他参数或元素均适用。

comparisons 每行基于相同历史和快照。inventory_rel 的分母为 reference_mol。retention_max 为逐原始天体保留率差的绝对最大值，share_max 为地幔来源贡献份额差，zone_max 为端元贡献份额差，分端元列为前者减参考的带符号差。cdf_max 先合并相同初始半长轴，stage_max 按最终质量分段重叠及 LGI 三阶段取最大值。pre、post、end 分别取 LGI 前靶体、碰后与模拟终态，4755 无 LGI。库存 ≤1%，各份额及保留率绝对差 ≤0.005，逐行同时满足才记通过。汇总按同一算例所有可用快照和两种 D0 对照全通过计数。

|目标|状态|对照|Ti D0 幔 ppm|Hf D0 幔 ppm|W 整体 ppm|Ti、Hf 通过数|
|---|---|---|---:|---:|---:|---|
|4189|[285](4189_events.csv)|[126](4189_comparisons.csv)|930.3311|0.227963|0.161708|7/8、1/6|
|2768|[193](2768_events.csv)|[42](2768_comparisons.csv)|886.0263|0.217616|0.158825|7/8、1/6|
|4755|[53](4755_events.csv)|[14](4755_comparisons.csv)|814.6009|0.200796|0.153950|7/8、1/6|

4189 终态缩放情景中 Ti 132 的库存差 0.910%，保留率最大差 1.489 个百分点。Hf X4-2、X17、X7 分别为 1.413%、0.983%、2.299% 与 2.299、1.609、3.694 个百分点。四者最大保留率偏差均出现在 4722（EF，0.83077 AU，26.6853 Myr 加入）。其保留率变化不能直接解释为它占地幔贡献份额的变化。建议列为 Stage B 来源回归案例。唯一通过的 Hf 点 X6-2 含硫。Ti 继续作为有条件参照，Hf 不支持无条件忽略分相，两个元素都缺少经校准的无硫有限 D 模型。

## 3 六价 W

[W 模块](../../../src/accrediff/trace_elements/tungsten.py)与 [Mo 模块](../../../src/accrediff/trace_elements/molybdenum.py)共用 Ma 成对求和与自洽迭代器。Jennings 表 3 的 W 参考 γ⁰ 为 3，C、Ni、O、S、Si 对 W 交互项分别为 −7.38、0、4.16、6.47、18.3，自作用为 0。ln γ⁰ 与 ε 均乘 1873/T。未假定 Mo–W 交互系数。以理想 ΔIW_X 计算 log Dˣ=log K+3log γFe−log γW−1.5ΔIW_X。独立算例核验三氧计量、四库重组和两相摩尔守恒。Huang 单独保留结构项，无 NBO/T 时拒算。

在真实原生 Fe–Ni–Si–O 局部组成中显式令活性 C=S=0，取 W 稀释极限。4189 有 260 行满足 X_Fe>0.75 可计算金属修正，其中 27 行 SiO₂ 筛查未通过。修正中位数 −0.56986 dex，范围 −1.43387 至 −0.41072 dex，包含无限稀释参考项，不能全归因于 Si。所有状态缺 Na₂O 和已验证联合域。Huang 另缺结构及活度定义。仅报告金属诊断和 W 整体库存，不计算真实核幔 W、Hf/W 或同位素年龄。

## 4 验证

[新增 28 项测试](../../../tests/test_trace_tihfw.py)。三目标 42 组固定分母终态用独立逆推、M1.7 参与率及归档载体浓度核对，误差低于 10⁻¹⁰，相摩尔比与正推共用。逐来源最大守恒误差低于 1.25×10⁻¹⁵。Huang 259 行复算表列 KD 及预测 log K；Jennings 53 行用表列活度还原 log K，舍入差低于 0.01404 dex。10 组 Ma 三元极限及六价合成算例通过。未重做实验回归。联合 197 项通过，保留一条 Jupyter 路径弃用警告。GMD 七本六表、Ruff 通过。上一批 Mo–Ru 已按用户批准结项。
