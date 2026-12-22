# Phase 2 安装与运行

开发版本 1.2.0.dev0。仅本地验收，未批准模型或对外分发。安装后的命令不依赖工作树。

```sh
accrediff-trace inventory phases.csv
accrediff-trace evaluate phases.csv --mass-kg 10000 --cmf 0.25
accrediff-trace audit
accrediff-trace replay --development --ru-mode 4 --output new-results
```

## 输入约定

```csv
source,element,bulk_kg,core_kg,mantle_kg
a,Ni,5,2,3
a,Co,2,1,1
```

每文件一个天体的同一终态。source 是互斥来源的唯一文本键，可组合端元、原始 ID 与加入事件。单位为 kg 元素质量，CMF 为分数。inventory 仅汇总已知相量，空相禁止填零，真实零幔量的来源份额返回 null。evaluate 要求 Ni 和 Co 来源集合相同，校验逐行闭合与总相容量，以行星质量乘 (1−CMF) 计算硅酸盐 ppm，四套参考分别给出残差，结构独立比较。输入方负责完整来源清单及相量的科学有效性，无法识别两个元素同时漏掉的来源。输出仅作诊断。

audit 核查版本化资源、Fischer 系数、Co 解析解、Rubie RB03 和 Dauphas 离散 CDF。replay 显式选择开发模型及 Ru 整体模式，固定 Quickstart 4189、2768、4755。输出目录须不存在。仅退出成功且生成 verified.json 时通过 21 表字节比对。依赖版本差异可能影响字节结果。未开放通用 N-body 文件导入、未授权模型预测或正式排名。

## 维护

[输入清单](inputs.txt)由四批文件访问清单及独立审核数据组成。更新时经审核后运行 tools/pack_trace.py，核对 PIN、重跑全套测试。PIN 用于一致性检查，不替代作者授权。参数 YAML 仅用于核查，Ni 使用原生 KDCalculator，Co 仍执行原有候选式。禁止通过改布尔值或绕过压力限制进行授权。正式使用需按模型、联合实验域、输入组成、应用范围、留出验证、参考表及批准版本逐项登记，另行批准。
