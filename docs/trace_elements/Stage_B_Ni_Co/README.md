# Stage B 第一批 Ni–Co 来源追踪｜集中待审

Stage A 已获批准。B1 实现限于 Quickstart 完全合并树及无硫开发参数。基线为 385562d 加工作区源码。未批准生产参数，未变更无硫主量求解器。Stage A 的历史清单继续对应整改前的快照。

## 实现与重放

- [共享传递](../../../src/accrediff/trace_elements/provenance.py) 用 simulation、goal、composition 和 key 区分事件版本。靶体与撞击体的父版本各消费一次。靶核旁路，靶幔参与 v，来袭核参与 u，来袭幔全部参与。显式保存局部核份额 p 和幔份额 p_mantle，避免用差值恢复极小份额。零参与量时不产生分配结果，内部占位只乘零。旧 replay 默认保留原表结构，B1 使用 versioned=True。
- [适配器](../../../src/accrediff/trace_elements/nico_sources.py) 逐目标仅重放一次化学计算。每个元素稀疏正推，消费后释放父状态，保留指定快照。对终态核、幔分别用转置反推，逐来源核验。正反向共用相份额，检验传递与归属。初始分相采用 4.928131416837783 Myr 的有效载体，保留更早的动力学加入记录。模拟终点 98.56262833675565 Myr 与上次状态更新时间分列。
- 联合标签为原始 ID、端元及主分支加入序号，同时保留 a0_AU、raw_line、join_Myr 和质量区间。混合端元每行给出该组分绝对质量，按原始天体求和核验，不重复乘权重。自定义表须保持原始动力学及载体端元总质量，改变主量初值需要重建上游输入。真实案例使用原始标签，混合测试在 4189 批次 8 中等质量交换两个来源的部分组分。
- [测试](../../../tests/test_trace_sources.py) 包含极小幔份额、解析两次合并、重复消费、同刻、混合端元、未知统计组、零分母、开发权限和三个目标。未建模的化学端元拒算。无有效分相时保留整体库存，分相留空。当前仅 Ni–Co 接入共享传递，其他元素逐批接入。性能尚未在更大规模数据上验收。

在仓库根目录使用已绑定 src 的环境执行

```sh
.integration/bin/python -I tools/trace_nico.py --development --goals 4189 2768 4755 --output .cache/b1/repeat
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```

## 验收证据

联合 234 项通过，含新增 9 项。Jupyter 路径弃用警告 1 条。GMD 七本六表通过，Ruff 通过。两轮六张表逐字节一致。

- [事件](events.csv) 共 531 个状态，质量 kg，库存 mol，P 用 GPa，T 用 K，local 字段沿用原生归一量。blocked 含原因链。2768 的 Ni 仅原生回归，2768 与 4755 的 Co 受压力域限制。禁止把缺失相当作零。
- [来源](sources.csv) 共 7848 行，包含 pre、post 与 end，多快照不能相加。Ni 的 7 个快照对照 M1.7。4755 无 LGI，仅 end。反向字段限有效终态。[误差](checks.csv) 按来源正反向摩尔差绝对值除以该相总摩尔量取最大。4189 的 Ni、Co 地幔分别为 1.263e-18、1.450e-18 以内，所有有效终态的来源守恒相对误差小于 6.34e-16。
- [端元](zones.csv) 与[批次](batches.csv) 先合并绝对量再求份额。retention 为本来源幔量除以本来源整体量。relative_contribution 为该来源在最终地幔该元素中的份额除以物质质量份额。4189 的 OC 贡献 Ni 35.76%、Co 35.95%，两者保留率分别为 12.63%、14.02%。八行端元结果复现 Stage A 预验证。
- [阶段](stages.csv) 以来源加入事件归属。4189 第 146 批 LGI 贡献物质 39.39%，最终地幔 Ni 64.12%、Co 62.56%。D17 按批次质量区间均匀分摊，IIa 与 IIb 之和单验 II，不与 II 重复加总。对照 M1.7 的 Ni 285 批、21 条阶段行，导出表最大份额绝对差分别为 4.159e-13、3.072e-13，均小于 1e-10。此项验证阶段算法，未增加后期物质或进行观测拟合。

建议批准 B1 开发范围并在下一批复用共享接口开展 Mo–Ru。科学许可、任意模拟适配与发布另行审核。
