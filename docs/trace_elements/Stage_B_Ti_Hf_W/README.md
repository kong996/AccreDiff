# Stage B 第三批 Ti–Hf–W｜集中待审

B2 已通过。B3 基于 385562d 加本地工作区，沿用 Stage A 参数与无硫主量模型。真实三树用于来源和敏感性检验。没有冻结新的分配模型。

## 计算口径

[入口](../../../src/accrediff/trace_elements/tihfw_sources.py)逐目标重放一次化学过程。[Ti/Hf 正推](../../../src/accrediff/trace_elements/lithophile.py)在 B3 路径直接计算两相份额 z/(1+z) 和 1/(1+z)，其中 z=D M/S。局部池、靶核旁路及未参与物质按原物质库继承。每次仅一个元素取有限 D。按源保存关键快照，独立从每个快照的核、幔逆序转置回溯至载体，再乘叶量。正反向共用局部份额。D0 时核来源份额分母为零，保留空值。不同 model、run 或快照禁止混合统计。

- D0 是完全亲石基准。fixed 使用原生局部比例，scaled 按参与质量近似缩放并加入 Co、Ti、Hf 联算。仅 4189 的 Co 全链可用。2768 和 4755 只报告 fixed 与 D0 对照。D0 共用一份来源结果。
- [14 个实验比值](../M1.3_literature_review/assessments/TiHf_S4.csv)分别作为全历史常数。zero_CS 仅描述实验表所列成分。通过数量不代表适用概率。库存误差以有限分配为分母，贡献差方向为 D0 减有限分配，fixed_vs_scaled 则为固定减缩放。库存上限 1%，保留率、单源、端元、径向 CDF 和阶段份额最大绝对差上限各 0.005。按快照分别判定。
- W 只计算 Quickstart 整体来源，核幔列留空。Jennings 缺独立 Na₂O，Huang 缺 NBO/T 及独立活度链，联合适用域未认证。事件表保留稀释金属活度修正和组成筛查，未将原生相量与实际 mol 混用。

## 4189 终态

1052 个原始来源、159 个加入批次。scaled 对照中 Ti 通过 7/8，132 的最大保留率差 1.4894 个百分点。八个 Ti 试验均未同时满足表列零碳硫。Hf 通过 1/6，仅 X6-2。三个表列零碳硫点均超过保留率容差。

|Hf 算例|库存相对差 %|单来源保留率最大差，百分点|端元份额最大差，百分点|阶段份额最大差，百分点|
|---|---:|---:|---:|---:|
|X4-2|1.413|2.299|0.081|0.098|
|X17|0.983|1.609|0.057|0.068|
|X7|2.299|3.694|0.132|0.159|

X17 的库存误差在 1% 内，个别来源的保留率仍超过 0.5 个百分点限制。分组归一化会弱化不同来源共同经历的库存损失。Hf 继续保留有限分配对照。EF 对整体 W 贡献 41.08%，不能据此推断地幔 W。

## 验收数据

- [事件](events.csv) 531 个状态。事件中分相列沿用 Stage A 选择，4189 为 scaled，其他为 native_fixed。各方案的[逐来源表](sources.csv.gz)共 103388 行，按 goal、element、model、run、snapshot 筛选后计算。质量 kg，元素 mol，时间 Myr。pre、post、end 分别为 LGI 前后和模拟末时，无 LGI 的目标仅 end。
- [快照误差](checks.csv)中正反向单来源差除以相总量，核与幔最大值分别小于 7.07e-18、5.02e-18，来源库存最大相对差小于 1.23e-15。W 逐状态核对整体量及快照叶集合。
- [182 条对照](comparisons.csv)全部复现 Stage A 通过判定。直接计算幔份额后 15 条 worst_origin 并列代表变化。测试确认新旧 ID 同载体，逐项重算与最大保留率差相距不超过 1e-14。[端元](zones.csv)按快照分列。[批次](batches.csv)和[阶段](stages.csv)以终态为分母。D17 按质量区间重叠计权，IIa 与 IIb 不与 II 重复相加。
- [W 合成事件](synthetic_W_events.csv)与[合成来源](synthetic_W_sources.csv)来自[测试](../../../tests/test_trace_tihfw_sources.py)的 fixture_w 和 w_phase_case。3 个初始载体、4 个来源组分、两次碰撞。W 六价采用 3 log γFe − log γW 修正和每 mol 幔 W 结合 3 mol 被动氧。最大残差 3.05e-12 dex 以内，幔正反向最大份额差 3.93e-17 以内，末态氧差绝对值 3.39e-21 mol 以内。仅验证条件链。
- 256 项通过，含新增 11 项，Jupyter 路径弃用警告 1 条。GMD 7 本 6 表和 Ruff 通过。B3 七表两次运行逐字节一致。B1、B2 各六表与旧基线逐字节相同。

## 复现

```sh
.integration/bin/python -I tools/trace_tihfw.py --development --goals 4189 2768 4755 --output .cache/b3/repeat
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```

建议批准本批开发验证范围，后续按既定计划审核 V–Cr。真实 W 分相、统一亲石近似和生产参数仍需另行审核。
