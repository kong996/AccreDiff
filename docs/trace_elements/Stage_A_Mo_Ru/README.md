# Stage A 第二批 Mo–Ru｜整体审核通过

TE-design-1.0，Quickstart 无硫主量基线。沿用[已审实验记录](../M1.3_literature_review/references/MoRu.md)和[M1.5 接口](../M1.5_partitioning/M1.5.2_interface.md)。本批提交整体库存、金属成分诊断和独立 Mo 分配算例。实际行星的 Mo 分相保留阻断，Ru 显式 Mode 4。无参数批准或综合拟合。

## 实现边界

- [Mo 核心](../../../src/accrediff/trace_elements/molybdenum.py)分别实现 Huang 与 Jennings 的 log K 目标。Huang 强制提供 NBO/T，未移植其他模型的活度。Jennings 表 3 按 1873/T 缩放 ε，γ⁰_Mo=1，采用 Ma 的溶剂自项、二元交叉项及 Mo 溶质项。δ=2log₁₀γ_Fe−log₁₀γ_Mo，log KD=log K+δ。保留 Si、O、Ni、Mo 自作用及交互项。C、S 仅隔离算例检查，无硫无碳情景显式取零。
- jennings_case 接受同一绝对摩尔基准的合成输入，按 Mo⁴⁺ 迭代两相总量、活度、交换及 S4。检查 10⁻¹⁰ dex 和 10⁻¹² 份额双判据，64 次完整求值上限。collision_case 验四库旁路和每 mol 幔 Mo 的 2 mol 被动氧。仅独立数值算例，调用方提供氧化物筛查值，未据此认证实际 P–T 覆盖及物理相容量。
- [行星回放](../../../src/accrediff/trace_elements/moru.py)读取 Ni–Co 主量求解器每步局部组成。仅在原生金属 X_Fe>0.75 时计算稀释极限 δ。X_Mo=0 是导出修正的参考点。分母限定 Fe、Ni、Si、O，FeO wt% 限定原生显式硅酸盐。不将原生相量与物理 mol 相加。所有行缺 Na₂O 实测约束及联合域认证，Huang 还缺结构及独立活度链。没有推算实际 KD、两相 Mo 或任何 Ru 相量。
- 对完全合并，按叶质量 kg × 端元丰度 g/kg ÷ 元素摩尔质量 g/mol，分别维护 Mo、Ru 的四端元整体绝对库存。两个元素均从已有锁定库读出，未重复加质量。保留原始 ID、a₀、加入事件及时间，直接按叶量求整体贡献。未选择 Ru Mode 4 时拒绝联合回放。

## 真实数据

[三目标汇总](summary.csv)共 1597 个来源、531 条状态。每个目标末次碰撞后库存保持至 98.56262833675565 Myr。Mo、Ru 的逐事件最大相对误差均小于 2.22×10⁻¹⁶，三个终态均与叶量独立求和一致。另用 M1.7 初始载体浓度重算并通过 10⁻¹⁰ 相对阈值。

|目标|来源|初始化及碰撞|整体 Mo ppm|整体 Ru ppm|δ 可计算行|X_Fe 未通过|
|---|---|---|---:|---:|---:|---:|
|4189|[1052](4189_sources.csv)|[143+142](4189_events.csv)|1.413375|1.053896|260|25|
|2768|[444](2768_sources.csv)|[97+96](2768_events.csv)|1.370633|1.016543|176|17|
|4755|[101](4755_sources.csv)|[27+26](4755_events.csv)|1.297619|0.956310|49|4|

4189 的 δ 中位数 −0.03220 dex，范围 −1.09686 至 −0.01612 dex。最大绝对修正出现在原始行 5298，X_Si=0.10558，X_O=0.00130。仅为状态等权统计。不得直接解释成终态地幔浓度变化。EF、EC、OC、CI 占整体 Mo 的 47.13%、30.17%、21.91%、0.79%，占整体 Ru 的 45.30%、32.94%、21.00%、0.76%。

## 验收记录

[新增测试](../../../tests/test_trace_moru.py)共 30 项。Huang S3 的 138 行分别复核回归预测及表列 KD，Jennings T4 的 21 行用表列 γ 检查换算，印刷舍入误差小于 0.00861 dex。与已有 Ma2001TernaryActivity 在五类交叉项及两个 Mo 浓度下对照。上述验证未独立重建全部多组分实验活度。联合测试 169 通过，保留 Jupyter 路径弃用警告一项。GMD 七本六表通过。Ni–Co 三张事件表和汇总表逐字节不变。新输出两次生成逐字节一致。[30 项输入与实现散列](manifest.csv)。

从仓库根目录执行，输出目录同名结果会重新生成。

```sh
.integration/bin/python -I tools/replay_nico.py --development --mo-ru-mode4 --output .cache/moru/repeat
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```

待验收项集中保留。Jennings 需要可溯源 Na₂O 及联合实验域、统一参与区物理摩尔映射和多组分活度实证。Huang 需要原始结构和活度实现。未完成前不得把合成算例转作生产分配。Ru 不进入默认地幔评价。第一批 Ni–Co 已通过审核。
