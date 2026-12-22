# Stage C 第四批 V–Cr｜集中待审

C3 已获批准。基于 385562d 和本地工作区，沿用 Stage A、B 无硫主量、联合相量和压力筛查。未批准外推、参数冻结或正式评分。三个 Quickstart 目标均只用于开发对照。

## 评价范围

[实现](../../../src/accrediff/trace_elements/vcr_evaluation.py)逐目标重放 B4，以已冻结来源、端元和组成表核验叶库存及物理质量。V(III)、Cr(II) 为交换拟合有效价态，沿用 1.5 与 1 mol O/mol 幔元素。固定 KD 下 log₁₀Dˣ = log₁₀KD − nΔIW_X/4。未拆分独立价态库。分配系数为摩尔分数基准，以下 V/Cr 均为元素质量比。

[整星对照](bulk.csv)只用整体组成辅助表。4189 的 V 81.018110 ppm、Cr 3658.806039 ppm、V/Cr 0.02214332。相对地球参考 100、4550 ppm 分别低 18.98%、19.59%，两者偏差相近使比值只高 0.752%。火星整体参考 100、4900 ppm，比值偏高 8.502%。比值不另加权。

[硅酸盐残差](silicate.csv)和[评分](scores.csv)保留四套参考，三目标终态分相均受阻，诊断及正式 Log-RMSE 留空，禁止排名。first_cause 表示联合历史的一条上游原因。T13 缺 V，Cr 观测仍保留。[条件约束](constraints.csv)采用 R_i=该元素幔量/整体量。若匹配参考，须有 R_V/R_Cr=(V/Cr)_sil,ref/(V/Cr)_bulk,sim。4189 对 PO14、M25、YM20 分别需要 1.54119、1.41072、0.92579。相对保留率可大于 1，无需截断。该约束不能确定两个保留率的绝对值，也不证明终态分相可行。

## 实验与谱系覆盖

[实验表](laboratory.csv)按原始行号和元素重建 Fischer A3 的 249 条记录。M01 为 0.5–3 GPa，M02 从 5 GPa 到 V 100、Cr 74 GPa，端点包含。低压 V 70、Cr 78 条，表列 X_C=0 子集分别 17、22 条，log KD 均方根误差 0.25367、0.13213 dex。高压零碳子集各 35 条，基式至 S3 分别从 0.38499 降到 0.13683、从 0.16651 降到 0.10498 dex。7 条 3.6 GPa Cr 记录无预测。all 与零碳子集不可相加。样本和标定重叠，缺独立硫列，不能按无硫独立留出验证解释。

[覆盖表](coverage.csv)按元素分列，同一状态不要跨元素重复加总。initial_supply_share 按初始化载体所在压力区间统计最终整体来料。inherited_blocked 可与本地越界重叠。4189 共 285 状态，123 低于下界，94 局部合格但继承失败，68 连续可算。初始化低于下界的来源占整体 V 6.966%、Cr 7.460%。line-5267 本地压力约 28.072 GPa，因来袭载体 6654 初始化约 0.46346 GPa 而中断。2768 和 4755 分别仅有 47/193 和 15/53 个状态连续可算。

## 局部敏感性

[子树表](subtrees.csv)每个连续状态有基式、S3 和两个 S3 扰动，共 130×4 行。仅对当前平衡池固定 KD、相量比、参与率及父库存，将氧化状态偏移 ±1。用逐来源保留率变化重建幔量，再以四库旁路和局部赔率独立复算。扰动不传递，不重解主量或氧预算。ratio_change_dex 以 S3 未扰动值为基准，vs_base_dex 以未修正历史为基准。

4189 支系 line-5318 的 13 个来源在 0.98448 GPa 合并。S3 基准幔 V/Cr 为 0.01974079。降低一单位时 V、Cr 幔量分别下降 6.21%、5.13%，比值降至 0.01951585。升高一单位时两者分别增加 1.43%、2.04%，比值降至 0.01962242。这是当前有限步长、不同分相及旁路库存共同作用的局部结果。高压支系 line-5278 的基式和 S3 幔比值为 0.031607、0.034977。两条支系都不代表最终行星。

## 复现与验收

```sh
.integration/bin/python -I tools/evaluate_vcr.py --development --goals 4189 2768 4755 --output .cache/c4/C_V_Cr
.integration/bin/python -I -m pytest -c /dev/null -p no:cacheprovider -q tests kong_2027_backup/work_flow_S_batch/test_batch.py
.integration/bin/python -I tools/check_quickstart.py
```

[专项测试](../../../tests/test_trace_vcr_evaluation.py)覆盖价态斜率、质量比、阶段 A 幔量、阶段 B 库存覆盖、缺测及异常注入。335 项通过，新增 14 项，已有 Jupyter 路径弃用警告 1 条。GMD 7 本 6 表、Ruff 通过。Stage B 29 表、C1–C3 14 表与原基线逐字节一致，C4 七表两轮一致。建议本批通过后进入 Stage C 综合审核。
