# Stage B 九元素来源追踪｜集中待审

四批均已获批。建议有条件接受 Quickstart 完全合并开发基线，允许开展 C1 输入校验。评分接入前须关闭下列 P0。分支 feature/trace-elements，HEAD 385562d 加本地工作区。本次只增加审查材料与复核脚本，未改求解器、接口和参数。

## 1 验收证据

- [重放散列](replay.csv)覆盖四批三目标真实回放 6+6+7+10 张表，逐字节相同。历史批次清单对应各自版本。266 项联合测试通过，Jupyter 路径弃用警告 1 条。GMD 7 本 6 表和 Ruff 通过。189 个设计基线文件、38 个 YAML 散列一致，模型索引中批准数为 0。
- [跨批核对](consistency.csv)逐行比较 531 个状态的事件键、父版本、参与率、温压、质量及时间等 12 列，四批完全一致。1597 个原始来源、285 个加入批次、7 个快照均按三目标去重。核对 83 组目标×元素×方案，203 组快照和 8781 行终态批次。终态逐叶重算质量 kg × 丰度 g/kg ÷ 摩尔质量 g/mol，最大相对差 4.45e-16 以内。共享端元表与摩尔质量，不能独立证明端元丰度。
- 核验快照来源唯一性、相和、份额及 R、E，按端元和加入批次复算终态份额，检查 LGI、D17 归一及 IIa+IIb=II。分母为零或相不可用时留空。[统一终态端元表](zones.csv)列出 27 组目标和元素的 108 行。Ti、Hf 取 D0 便于对照，全部有限分配保留在 B3。mantle_available 仅表示有数值。
- [B1](../Stage_B_Ni_Co/README.md) 4189 可用 Ni、Co 双相开发结果。2768 Ni 仅原生回归，4755 Ni 可作开发分析，后二者 Co 受阻。[B2](../Stage_B_Mo_Ru/README.md) Mo 真实整体及条件合成链，Ru 仅 Mode 4。[B3](../Stage_B_Ti_Hf_W/README.md) Ti、Hf 均有 D0 与固定有限 D，4189 加缩放诊断。Ti 7/8、Hf 1/6 通过 4189 终态缩放误差预算。W 真实整体及六价合成链。[B4](../Stage_B_V_Cr/README.md) V、Cr 有 130 个连续可算状态，三目标终态均受阻。禁止将局部归一化后的来源份额直接用于终态。
- 4189 中 OC 提供 27.71% 质量，贡献开发态地幔 Ni 35.76%、Co 35.95%。LGI 贡献的最终地幔份额为 64.12%、62.56%，按物质首次加入归属。Ni–Mo–Ru 可比较整体供给，地幔三元素联合验证仍受阻。

## 2 共享接口与准入门槛

[共享算法](../../../src/accrediff/trace_elements/provenance.py)已覆盖状态版本、双相传递、反向查询、整体路径和统计。四批各自重放主量模型。Ni–Co 支持同一天体混合组分，后三批真实入口沿用单端元来源表。部分快照和分组列依赖批次，尚无任意模拟的统一运行接口。

1. **P0 来源完整性**。[负例](negative.csv)用 4189 Ni 终态副本注入错误。重复 5796 或仅清空其 mantle_mol 时 metrics 仍给出 OC 份额 36.214% 或 35.309%，原值 35.765%。未修改正式数据。评分前按模拟、组成版本、目标、方案、元素、状态、来源及端元等联合键检查唯一性，核对预期来源集合与库存总量，部分缺相必须报错。允许同一原始 ID 不同端元，整相受阻保留空值，合法零库存单测。
2. **P0 统一科学资格**。V–Cr 的 zones、batches 缺 model，只有在确认来源表全为 bulk 后，审核脚本才做显式映射。Ti–Hf–W 的 run 混有数字及文本，必须按文本读。统一 model/run、快照键、分母、单位、失败原因、版本与审批标记。区分 bulk、development、native_only、sensitivity、synthetic、blocked 和正式许可。缺少许可默认排除，未通过不得进入生产评分。空 A 集返回不可评价及原因，禁止填零。CMF 独立评价，避免按元素重复计数。
3. **P1 性能及通用输入**。大规模生产前增加单次化学回放、多元素共享事件缓存、分块输出、混合端元跨批回归。V–Cr 默认导出每个有效状态的逐来源明细，适合作为审查模式。长链应改为按需展开或流式输出。实际 Quickstart 仍依赖项目文档和工作簿，发布包独立运行未验收。
4. **专项科学限制**。补足 Mo/W 的独立组成与适用域、Ru 分相、V/Cr 低压覆盖，继续审核 Hf。上述问题只阻塞相应科学结论。C1 可先用 4189 Ni–Co 及合成基准验证两套 BSE、两套 BSM 接口、对数残差、独立 CMF、拒算及外推传播。不得把 Quickstart 目标自动指定为地球或火星标准。

## 3 效率

Darwin arm64，常用数值线程环境变量固定为 1。[三目标实测](runtime.csv)为每批新进程一次，含导入和输出，峰值为进程 RSS。四批约 9.62 秒，Ti–Hf–W 为 4.25 秒、268.56 MiB，输出 103388 条来源记录。单次结果只用于定位成本。

[扩容测试](scale.csv)固定两个初始化和一次碰撞，一个元素、每来源 1 mol，传递系数预置，化学求值次数为零。每档独立进程预热一次再取五次中位数。核心含正反向，统计含组装及份额计算，输出为未压缩 CSV。10³、10⁴、10⁵ 来源核心分别约 2.22、18.51、184.24 ms。10⁵ 来源统计 33.90 ms，写表 323.48 ms，进程峰值 365.28 MiB。相对导入后峰值的增量约 4.55、39.44、246.19 MiB。相邻档核心耗时和增量峰值均未触发 15 倍预警。未验证长链、九元素同时求解或真实化学求值数随来源数变化，完整 M1.9 性能验收保留到 C。

## 4 复核

在相同基线与已绑定 src 的环境，仓库根目录执行以下命令。重放写入 .cache/stage_b 并更新本次验收 CSV。若要保留首次计时请使用独立副本。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.integration/bin/python -I .cache/stage_b/replay.py
.integration/bin/python -I .cache/stage_b/audit.py
.integration/bin/python -I .cache/stage_b/scale.py
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```
