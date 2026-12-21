# 冻结场交叉研究（不是新稳定版）

报告：[图文HTML](../../docs/V15_AUDIT/REPORT.html) · [Markdown](../../docs/V15_AUDIT/REPORT.md)。数值CSV与保存场SHA见同目录报告附件。

复算需要v1.4.0完整本机场树与分析依赖。将本目录三个py复制到新的 `v1/experiments/V15Audit` 后执行 `research.py`、`thermal.py`、`report.py`。脚本按原路径取4套指定检查点，不启动Fluent、不写父场；目录深度不可随意改变。`thermal.py`导入research时会重新计算交叉RF矩阵，属于重复校验，不是新增独立样本。

电流扫描为冻结σ下I²缩放；本轮没有新的非线性耦合、低Re湍流或点火结果。计划中的BF600、TRANSPLANT27、LAM_ORIG尚未执行，不得按本报告声明已验收。未修改规范C或v1.4.0标签。
