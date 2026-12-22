# mesh：原始网格文件

- **是什么**：早期/基础网格源文件，不是已配置好的 Fluent 算例。
- **文件**：`1/128.msh`、`1/128.scdoc`（原始网格/几何文档）。
- **怎么用**：只作几何/网格重建或核对输入；**不要直接拿它替代已核对的父子配对场**（物性、区号、UDF 映射都必须与 `FINAL/` 的包一致）。
- **相关算例**：网格敏感性历史研究见 `../experiments/Mesh14`、`../experiments/Mesh16` 与 `../RESULTS/07_mesh.png`；v1.4 中/细网算例包在 `../FINAL/03_Q01_Medium_Grid`、`../FINAL/04_Q01_Fine_Grid`。
- **返回**：[v1 总体导览](../README.md)。