# M1.3 文献调研与实验数据审核

依据 [M1.1](../M1.1_scientific_objectives_and_model_scope.md) 和 [M1.2](../M1.2_element_inventory_classification_and_implementation_scope.md)。当前完成 [Rubie2015 七步审核](references/Rubie2015.md)，[Rubie2011 审核通过](references/Rubie2011.md)。[Fischer2017 审核通过](references/Fischer2017.md)。[Gu2023 审核通过](references/Gu2023.md)。[Dale2025 审核通过](references/Dale2025.md)。[Kong2026 综合对照已通过](references/Kong2026.md)。

[九元素综合审核与冻结判定](Nine_elements.md) · [候选版本清单](assessments/Nine_candidates.csv) · [温压覆盖](assessments/Nine_PT.csv)。四批及综合方案六项结论已通过。

[M1.3 总结与整体验收](Acceptance.md) · [文件校验清单](inventory.csv)。各专项均已通过，里程碑整体待作者确认。

## 数据入口

- [文献索引](literature_index.csv) 按 reference_id 关联笔记。类别 L1 原始实验、L2 汇编与参数化、L3 行星模型、L4 组成数据、L5 综述。source_locator 中的 Zotero 键相对本机 Zotero/storage，原文独立保存。空 DOI 表示尚未登记。
- [模型索引](model_index.csv) 按 model_id 关联 parameters 中的候选 YAML。source_data 指上游实验，reference_id 指本次转录文献。sha256 为 YAML 校验值，source_sha256 为原始补充文件 校验值。
- [方法对照](planetary_models/Rubie2015_vs_Kong2026.md) · [待办与逐元素证据](assessments/Rubie2015.md) · [基准数据说明](benchmarks/README.md)。
- compositions/endmembers 保存初始数据；[M1.3.9 地球与火星参考组成及 CMF](compositions/Observations.md) 六项结论已通过。partitioning 下按九种目标元素维护专题审核，优先级与计算模式、适用等级分开。

## 状态与版本

文献按 registered → acquired → extracted → verified → reviewed 管理，可 deferred 或 excluded。模型按 candidate → extracted → standardized → reproduced → assessed → approved 管理，可 deferred 或 rejected。文献通过不自动批准模型。原文公式、变量、单位、拟合质量、实验联合范围、参数协方差、转换和独立复算需分别记录。null 或空白为待核或原文未列，不作零处理。TEST 标识仅预留，pending 不代表已验证。

参数版本独立于软件版本。元数据修订增补丁号，兼容扩展增次版本，改变数值的修订增主版本。冻结记录不可覆盖。当前全部为文档候选，禁止运行时自动加载。所有模型须经项目作者单独审核批准才能进入正式运行参数库。模拟记录须关联代码提交、模型与参数版本、校验值、原文、模式、等级及外推策略。

## 原始实验专项审核

[Ni 与 Co 联合审核](references/NiCo.md) · [逐点复算](assessments/NiCo_A3.csv) · [回归比较](assessments/NiCo_fits.csv) · [库存验证](assessments/NiCo_verification.csv) · [参数补充证据](assessments/NiCo_evidence.yaml)。首批四项结论已通过，参数未冻结。

[Mo、Ru 第二批已通过](references/MoRu.md) · [Mo 四参数回归数据](assessments/Mo_Huang2021_S3.csv) · [Mo 活度换算](assessments/Mo_Jennings2021_T4.csv) · [Ru 无限稀释数据](assessments/Ru_Mann2012_EA4.csv)。

[Ti、Hf、W 第三批已通过](references/TiHfW.md)

[V、Cr 第四批已通过](references/VCr.md)

[原始端元与初始库存专项审核（已通过）](compositions/endmembers/Nine_review.md) · [九元素输入](compositions/endmembers/Nine_input.csv) · [情景对照](compositions/endmembers/Nine_scenarios.csv)

[端元补充审核（已通过）](compositions/endmembers/Alexander_review.md) · [九元素 v2](compositions/endmembers/Nine_input_v2.csv) · [计量检验](compositions/endmembers/Dale_stoichiometry.csv)
