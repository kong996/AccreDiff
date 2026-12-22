# Stage C 第三批 Ti–Hf–W｜集中待审

C2 已通过。本批基于 385562d 加本地开发工作区。未修改分配参数、参考审批、主量求解器或 B3 分相算法。三个 Quickstart 目标仅供对照，未指定行星类似物。

## 方法与复现

[实现](../../../src/accrediff/trace_elements/tihfw_evaluation.py)逐目标调用 B3，校验来源清单、端元组成、14 个实验点、四套硅酸盐参考、整体辅助表和质量比表的冻结散列。从来源摩尔量重算元素质量并核对库存。整体 ppm 用行星总质量，硅酸盐 ppm 用模拟质量乘 (1−CMF)，不改用观测 CMF。

```sh
.integration/bin/python -I tools/evaluate_tihfw.py --development --goals 4189 2768 4755 --output .cache/c3/repeat
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```

[测试](../../../tests/test_trace_tihfw_evaluation.py)含 B3 快照幔量独立对照、残差恒等式、比值约束、异常输入和六价 W 验证。321 项通过，新增 16 项，已有 Jupyter 路径弃用警告 1 条。Ruff、GMD 七本六表通过。Stage B 29 表、C1 4 表、C2 5 表与既有基线逐字节一致，C3 五表两轮一致。

## 4189 重点结果

[逐元素残差](silicate.csv)与[评分](scores.csv)共 59 个目标与方案组合、236 个独立参考对照、708 行逐元素记录。D0 为 Ti、Hf 同时完全亲石。每个有限方案仅改变 changed 所指元素，另一元素仍为 D0。fixed 固定主量相比例，scaled 采用参与质量缩放和相量迭代。4189 有两种对照，2768 和 4755 因 Co 历史受阻仅提供 fixed。14 个 D 均为单点全历史压力测试，未标定适用概率。zero_CS 只描述原始实验。within_budget 是 B3 终态近似误差判定，超限算例仍展示但不可据此授权。

D0 硅酸盐 Ti 930.331083 ppm、Hf 0.227963 ppm。diagnostic_log_rmse 仅对 Ti 和 Hf 等权计算，均为 2/3 覆盖。以下为 dex。

|方案|PO14|M25|YM20|T13|
|---|---:|---:|---:|---:|
|D0|0.127512|0.097241|0.030469|0.037495|
|Ti 132 scaled|0.129583|0.099346|0.032809|0.034969|
|Hf X7 scaled|0.132306|0.101986|0.034863|0.035261|
|Hf X3 scaled|0.133715|0.103392|0.036272|0.034853|

有限方案的带符号残差减 D0 残差等于 log10(有限幔量/D0 幔量)，参考值约去。4189 scaled 最大绝对偏移为 Ti 0.003933、Hf 0.012697 dex。Hf 零碳硫三点 X4-2、X17、X7 分别约 −0.006092、−0.004247、−0.009870 dex，全部超过来源保留率容差。X7 对 T13 的误差下降不能证明 D0 合格或 X7 适用于该行星。四套参考分别报告，未择优或跨集评分。

## Hf/W 与 W(VI)

[整体量](bulk.csv)为辅助对照。4189 整体 Hf/W 元素质量比 1.025571。整星比值、硅酸盐比值及同位素计时分开处理。比值与其组成元素不重复计权。

[约束表](constraints.csv)仅列 D0 和 Hf 变化方案，避免重复计算 Ti 对照。令 R 为同套硅酸盐参考的 Hf/W 质量比。按模拟幔 Hf 丰度计算匹配 R 所需的 W 丰度 Hf_sil/R，再乘 (1−CMF) 除以整星 W 丰度得到所需 W 保留率。within_inventory 只检查是否超过可用总量，不保证分配平衡或同时满足独立 Hf 和 W 丰度。4189 D0 下 PO14、M25、YM20、T13 分别要求 4.083%、4.745%、29.363%、34.973%。X7 scaled 下 PO14 降至 3.991%。

真实 W 缺独立 Na₂O、NBO/T、相应活度与联合域认证。W 幔预测、硅酸盐比值预测、对应残差、三元素联合评分与正式排名全部禁用。[合成输入](fixture.json)沿用 B3 三个载体四个组分两次碰撞，在同一摩尔基准下验证六价 Jennings 修正、每 mol 幔 W 绑定 3 mol O、正反向和氧守恒。[合成结果](synthetic_W.csv)仅用于数值回归，不能移植到真实目标。
