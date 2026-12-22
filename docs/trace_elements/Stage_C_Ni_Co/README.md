# Stage C 第一批 Ni–Co｜集中待审

Stage B 已获批准。C1 以 385562d 加本地工作区为基线。正式参数、参考集和类比行星资格均未批准。当前所有真实比较以 comparison_only 导出。未调整 EF、CMF 或分配模型。

## 两项 P0

1. [来源校验](../../../src/accrediff/trace_elements/provenance.py)在归一化前检查来源与端元联合键、组分权重和、非负有限库存、逐行两相和及缺相状态。真零保留，整相受阻保留空值。共享 metrics 的 expected 参数用于传入独立预期集合。仅给子集无法识别整行丢失。C1 入口强制读取冻结来源清单，按目标、端元、原始 ID、初始载体、加入批次对齐，再验轨道、时间、质量、整体量、两相合计及模拟浓度。4189 的 5796 重复与单行缺幔量均拒绝。原始 OC 地幔 Ni 份额保持 35.764692%。
2. [评价规则](../../../src/accrediff/trace_elements/evaluation.py)为四批 Quickstart 表提供模型、方案及快照键规范化。Ti/Hf 试验号按文本读，V/Cr 受阻汇总只允许 bulk。正式评分要求 valid、Level A、参数批准及冻结、联合域有效、来源闭合、观测可比、无外推、参考批准。缺少必选项不排名。仅合成测试启用全部通过的对照。真实回放不执行外推，测试验证祖先事件标志在终态仍排除。通用外推授权和边界数据生成不在本批。

## 输出及解释

- [库存复核](audit.csv)从各来源幔摩尔量求和，乘 kg/mol 和 10⁶，除以模拟质量乘 (1−CMF)。含地壳整体硅酸盐，未代入参考 CMF。2768 Ni 是 native_only，回归值仅在库存复核中列示。2768、4755 的 Co 受阻。
- [丰度残差](residuals.csv)按 M1.10 基线散列校验参考表。比值为预测除以参考，残差为该比值的常用对数，正值高估。零预测保留零比值，不加伪计数。上限和缺测单列，不计算对数残差。
- [评分](scores.csv)四套参考 1.0.0 分开计算。diagnostic_log_rmse 按可用元素等权取对数残差平方均值的平方根。common_elements 为同一目标跨四套参考的共同有效集合。不同目标比较前仍须对齐集合。4189 覆盖 2/2，4755 仅 Ni，2768 无可用预测。正式 A 集为空，formal_log_rmse 全空，rankable 全假。未把参考集当作独立重复样本。
- [结构对照](cmf.csv)独立于丰度。Earth_W18 用 0.325 为中心，0.003 为原始不确定度。火星保留两种区间，delta_pp 为模拟值减最近区间点后乘 100，min_pp、max_pp 为相对两个端点的偏差。未选取更接近的情景，未用回归常数 0.182。
- 4189 的 Ni、Co 为 1666.81884、91.11004 ppm。对 PO14 均低约一成，CMF 27.25018%，较地球中心低 5.24982 个百分点。该目标未预选为地球或火星类似物，EF 可能涉及校准，不能据此作独立科学验证或排名。

## 复现

```sh
.integration/bin/python -I tools/evaluate_nico.py --development --goals 4189 2768 4755 --output .cache/c1/repeat
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```

[入口](../../../src/accrediff/trace_elements/nico_evaluation.py)与[专项测试](../../../tests/test_trace_evaluation.py)。Stage B 四批 29 表与既有基准逐字节一致，C1 四表两次运行一致。GMD 七本六表及 Ruff 通过。本批保留四批独立化学回放，未解决大规模联算与任意模拟输入。

联合测试 289 项通过，新增 23 项。已有 Jupyter 路径弃用警告 1 条。
