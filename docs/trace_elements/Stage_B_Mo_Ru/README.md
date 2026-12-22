# Stage B 第二批 Mo–Ru｜集中待审

B1 已通过。本批以 385562d 加本地开发工作区重放 Quickstart。没有变更主量求解器、端元丰度、实验参数或审批状态。

## 真实 N-body 整体库存

[入口](../../../src/accrediff/trace_elements/moru_sources.py)调用 Stage A 无硫、无碳开发回放，要求显式选择 Ru Mode 4。叶量为 kg × (g/kg) ÷ (g/mol)，来自已锁定的质量。每个原始天体沿用 Quickstart 单一端元。每个目标只重放一次化学过程。[共享路径](../../../src/accrediff/trace_elements/provenance.py)正向合并不相交的来源集合及元素摩尔量，逐状态对照 Stage A 四端元合计。反向从快照沿父版本返回初始载体，要求叶集合与正向结果、主分支加入批次三者一致，再按叶量复算。完全合并、无逃逸时整体来源的传递权重为 1。

- [事件表](events.csv)含 267 个初始载体和 264 次碰撞。Mo_status=blocked 专指分相。Jennings 缺独立 Na₂O，Huang 缺 NBO/T 和独立活度链，联合适用域及局部绝对相量未认证。逐行见 Jennings_flags 和 Huang_flags。稀释金属修正仅作诊断。Ru_status=bulk_only 表示 Mode 4。核幔量、保留率、相对地幔贡献均留空。
- [来源](sources.csv)按目标、元素、快照、原始 ID、端元、加入事件索引。pre 和 post 以 LGI 时间观察，end 在 98.56262833675565 Myr 观察。4755 仅 end。各快照分母为当时天体的该元素整体库存。三个目标共 1597 个来源、285 个加入批次。7848 行含两个元素及重复快照，不能跨快照相加。
- [端元](zones.csv)、[批次](batches.csv)、[阶段](stages.csv)以终态整体量为分母。D17 按质量区间重叠分摊，IIa 与 IIb 加总核对 II。4189 的 EF 提供 30.95% 质量、47.13% Mo 和 45.30% Ru。第 146 批 LGI 提供 39.39% 质量、40.13% Mo 和 40.35% Ru。此结果只反映物质供给。
- [数值核验](checks.csv)最大逐状态相对差 Mo 4.80e-16 以内、Ru 6.43e-16 以内。三目标各元素终态贡献份额和偏离 1 不超过 1.12e-16。对照 Stage A 叶量和 B1 批次质量，用于验证传递和统计，未独立标定端元。

## Mo 条件分相

[合成输入与断言](../../../tests/test_trace_moru_sources.py)中的 chain 提供 3 个初始载体、4 个来源组分和两次碰撞，局部相量均用 mol。调用 mo_phase_case，逐状态应用 Jennings 自洽分配和金属活度修正，继承未参与相及剩余氧。初始氧未绑定，每 mol 幔 Mo 绑定 2 mol O。缺事件、组成筛查失败、氧不足及输入真实模拟表均拒算。独立于行星数据，不提供将缺失输入默认补零的入口。

[合成事件](synthetic_events.csv)最大残差 6.151e-13 dex。[合成来源](synthetic_sources.csv)正反向最大单来源差除以相总量，核 4.244e-17、幔 7.973e-17 以内。该算例终态氧差为 0 mol。正反向共用分配系数，另以解析链核验旁路及参与比例。合成链不能证明实际行星实验覆盖。

## 回归与复现

245 项通过，包括新增 11 项，Jupyter 路径弃用警告 1 条。GMD 7 本 6 表、Ruff 通过。两次真实回放六表逐字节相同。B1 六表回放与历史基准逐字节相同。合成表由上述测试的 chain 输入调用 mo_phase_case 单独导出。

```sh
.integration/bin/python -I tools/trace_nico.py --development --goals 4189 2768 4755 --mo-ru-mode4 --output .cache/b2/repeat
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```

建议通过本批整体来源与受限分相开发验收。真实 Mo 分相、Ru 核幔模型及正式科学拟合仍待独立审批。
