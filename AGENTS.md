# 接手 ICP 项目

跨 Agent 通用规则见授权私有知识库的 agent/START.md 与 agent/RULES.md。具体计算与发布要求以本页及算例说明为准。

7. 本机 ICP 研究工作台见 dashboard-local/README.md，双击 dashboard-local/start.cmd。每次研究收尾同步更新 ICP-Research-Dashboard/data.js 的日期、分支状态、结论和下一步，必要时补 dashboard-local/links.json 与 extras.js，执行 README 的两项检查。目录为本机独立维护，禁止将本机路径和私有资料打进公开站点。

1. 从 [唯一状态页](docs/CURRENT_STATUS.md) 读取当前标签、试验编号、结果和未解决问题。再查 `git status --short --branch`、`git log -5 --oneline --decorate`、`git tag --points-at HEAD`。实时提交数和标签数用 `git rev-list --count HEAD` 与 `git tag --list` 统计。
2. 看 [目录地图](docs/REPO_LAYOUT.md) 和 [当前运行配方](cases/C90/README.md)。克隆仓库不含本机大文件。输入缺失就报告文件名和哈希，不能用 E19、未配置的裸网格或历史同名文件替代。流量以 kg/s 保存，须回读并检查实际通量。
3. `v0/` 原样只读。`v1/reference/` 只作参考，禁止将第三方源码拷入 src。`v1/v1.1.1/original`、旧输入和已交付场保留。不要执行历史清理或覆盖脚本。可读取日志和算例，旧版代码按 `git show v1.0.0:src/udf/main_udf.c` 等方式取。
4. 新计算在 `v1/experiments/<试验号>/<新目录>`，全路径 ASCII。只复制经核对的输入和两份源文件，禁止复制 libudf。核对版本、区号、入口、初场、UDS 开关与源码哈希。C90 必须单计算进程，绝不套旧 D3 / control_state 流程。只控制自己启动的 Fluent 进程。
5. 桌面与外部代码、令牌、服务连接文件、二进制场、编译结果不入 Git。每次留下父试验、操作、步段、场与日志对应关系。报表区分末行与检查点。P7、P20、原生能源、质量、热源位置、温度和电流须联合核验。遇到 `[C90] STOP`、输出中断或热场异常立即停算，保留现场。
6. 试稿留在工作区。验证并干净重启后才发布两份规范源码到 `src/udf`。同步更新算例清单、`docs/CURRENT_STATUS.md`、`docs/VERSION_HISTORY.md` 和报告。只暂存明确的文件，审查差异。按 `feat(vX.Y)`、`fix(vX.Y)`、`docs` 分类提交。稳定版打附注标签，按授权同步指定分支与本次标签，核验远端对象。禁止直接改旧标签。
