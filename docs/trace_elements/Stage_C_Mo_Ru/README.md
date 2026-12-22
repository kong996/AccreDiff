# Stage C 第二批 Mo–Ru｜集中待审

C1 已获批准。C2 在 385562d 加本地开发工作区执行，未调整端元、实验参数、真实分相限制或参考许可。Quickstart 三目标均为开发对照。未指定任何目标为地球或火星类似物。

## 运行与校验

[评价模块](../../../src/accrediff/trace_elements/moru_evaluation.py)分别重放 Ni–Co 和 Mo–Ru，逐行要求事件键、父版本、目标、模拟、组成、时间、质量、温压、参与率一致。每元素按 M1.10 清单核验来源、端元丰度及观测表，再复算每个来源的 kg × g/kg ÷ g/mol。实际比较采用同一终态的整星质量。Ni 地幔用模拟 CMF，核幔合计和硅酸盐 ppm 独立核对。仍需两次主量回放，未实现共享缓存。

```sh
.integration/bin/python -I tools/evaluate_moru.py --development --ru-mode 4 --goals 4189 2768 4755 --output .cache/c2/repeat
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```

## 整体库存与联合供给

[整体辅助对照](bulk.csv)只取 M1.3.9 的 auxiliary.csv 中 McDonough 2025 v2 表 8、Yoshizaki Mars 表 8+9 的 bulk_ppm。paired_set 仅关联相应的组成集。按 1000 × 元素 mol × 摩尔质量 g/mol ÷ 天体 kg 计算 ppm。残差为 log₁₀(模拟/参考)。所有整体残差排除在正式拟合之外，未使用硅酸盐、核或分配系数作整体参考。

|4189 元素|模拟整体 ppm|地球整体 ppm|残差 dex|火星整体 ppm|残差 dex|
|---|---:|---:|---:|---:|---:|
|Ni|15115.337754|18800|−0.094740|13600|+0.045879|
|Mo|1.413375|1.87|−0.121584|1.60|−0.053862|
|Ru|1.053896|1.31|−0.094473|1.30|−0.091145|

[来源供给](supply.csv)中 grouping 的 zone 和 batch 分别按四端元及首入主分支批次归一。两种投影不可叠加。4189 中 EF 质量份额 30.95%，Ni、Mo、Ru 整体贡献为 35.94%、47.13%、45.30%。该差异可用于分析吸积物质供给，不能据此推断 Ru 幔保留率。整体数据没有增加含硫处理或晚期物质。

## 分相及参考缺口

[硅酸盐逐项结果](silicate.csv)保留四套参考的实测或估计状态、版本、预测是否可用及排除原因。Mo 受 Na₂O、NBO/T、独立活度与联合域约束，具体缺口依模型而异。Ru 仅 Mode 4，不计算核幔丰度。T13 的 Mo 观测缺失独立记录，不从 YM20 借值。T13 Ru 的 2.6 ppb 对应 0.0026 ppm。无有效预测时禁止计算幔 Mo/Ru、核幔浓度比或填零。

[覆盖及评分](coverage.csv)每目标每参考一行。4189 和 4755 仅 Ni 可作地幔诊断，2768 的 Ni 仅供原生回归。subset_log_rmse 只描述可用子集，单元素时等于绝对残差。三个目标的 Mo_Ru_n 都为零。Mo_Ru_log_rmse、joint_log_rmse 和 formal_log_rmse 全部缺失，不排名。正式评分还需要已批准的模型、参考和完整科学资格。

[合成输入](fixture.json)从 B2 测试 chain 固化，3 个初始载体、4 个来源组分、2 次碰撞。以独立绝对摩尔输入调用 Jennings 迭代及正反向传递。[合成结果](synthetic_mo.csv)核对两相量、氧收支和来源反推。幔保留率约 0.2075%，氧差 0 mol，最大求解残差 6.151×10⁻¹³ dex 以内。未提供实际行星硅酸盐质量，不生成 ppm 或观测评分。今后真实 Mo 分相获准后须另接入物理质量与适用域审核。

[专项测试](../../../tests/test_trace_moru_evaluation.py)覆盖三目标、历史错配、来源缺失、虚构 Ru 相量、Mode 4 显式选择及合成输入异常。首轮发现全缺失目标残差列类型问题，已改为浮点缺失值。C2 五表重复运行一致，C1 四表及 Stage B 二十九表逐字节复现。GMD 七本六表与 Ruff 通过。

联合测试 305 项通过，新增 16 项，已有 Jupyter 路径弃用警告 1 条。
