# src/udf/history —— 版本快照（仅存档）

这里放**已发布版本**与**未验证过程稿**的 UDF 源码快照，只为追溯与对照，**不参与构建**。

- 构建唯一认的是 `../main_udf.c`（当前 = v1.0 工程重构版）。
- 把算例拷到工作目录时，**只拷 `../main_udf.c` 和 `../air_property_0_1atm.c` 两个文件**，不要整个目录拷过去——Fluent 会编译工作目录里的所有 `.c`，同名宏/函数重复会让编译失败。

| 文件 | 对应版本 | 说明 |
|---|---|---|
| `main_udf_v12_20261212.c` | v1.2 | 三分支 β（D3-2015 Fig.4）、`P_dep` 记账、场快照 `profile_it*.csv`、`floor_steps`、`p_deadband`、`mpp_guard`。**研究稿，未通过完整验收** |

v0.1–v0.21 的快照不在这里，用 tag 取即可：

```
git show v0.15.0:src/udf/main_udf.c
```