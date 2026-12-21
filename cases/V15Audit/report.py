from pathlib import Path
import csv,json,html,shutil,re
R=Path(__file__).resolve().parents[3];O=R/'v1/RESULTS/V15Audit';D=R/'docs/V15_AUDIT'
D.mkdir(exist_ok=True)
def table(name):
 rows=list(csv.DictReader((O/name).open(encoding='utf-8-sig')))
 def fmt(v):
  try:return f'{float(v):.6g}'
  except ValueError:return v
 return '<table><tr>'+''.join('<th>'+html.escape(k)+'</th>' for k in rows[0])+'</tr>'+''.join('<tr>'+''.join('<td>'+html.escape(fmt(v))+'</td>' for v in row.values())+'</tr>' for row in rows)+'</table>'
text='''# v1.4.0 后续研究：代码、能量路径与冻结电导率交叉诊断

本轮已完成：规范源码静态审计、4个保存温度场×2张电导率表的8次独立RF线性求解、48个冻结场电流缩放点、原生边界热流拆分、径向热源累计积分和Cp/H分段检查。没有新增耦合CFD长跑、冷态点火或AKN结果；下面的三组耦合实验是待执行配方。所有新结果写入新目录，v1.4.0规范源、已交付场和旧标签不改。

## 1. 对提示中判断的审查

同意Q01仅作为热源模型对照；但“热等效基准”也不代表完全验证：五点仍只有2/5在误差棒内，平均焓和流场尚有差异。C90FullR功率与收支闭合，因此优先拆解热量分配，合理。

qJ峰在r≈16 mm，确实比Yu2019的r≈34 mm更靠轴。“更靠壁”这个说法应纠正；但单个峰位不能代替累计径向分布。本轮新增CDF如下，积分只取有效流体区12和UDM20。

大回流质量意味着开放边界值得研究，却不等于一个已证明的额外热损。回流、壁损、净出口能流互相耦合，不应重复相加。提高回流温度会引入额外能量，必须记入边界能量账；“邻近单元”方向选项也不是自动温度闭合。

原物性按用户提供的西安交大来源作为工作基线保留。该来源是用户陈述；原始下载记录、组分和压力元数据仍需补证，不能因结果差而整表否定，也不能将文件名当作数据库证明。

## 2. 电流与负载：本轮新增的关键证据

峰值相量下平均焦耳热q=0.5σ|E|²。代码K=P/I_peak²，若用常规耗散电阻定义，则R_eff=2K；17.5倍比值不变。这里不是包含铜耗与匹配网络的实际端口阻抗。

同一个C90FullR温度场：原表K=0.118416，LTE表K=0.111484 W/A²，30kW电流503.333→518.745 A，约+3.06%。同一个Q01场，27kW需567.404/560.593 A。EM01保存3000步场需1380.37/1373.53 A（27kW），两表很接近，远高于Q01场。

因此，固定17.5倍的电导率表比例错误、固定2π或峰值/RMS错误，不是这些交叉结果的首要解释。最优先假设是高电导区与线圈场的空间重叠随热反馈改变，导致负载下降；这不等于已找到其流动、壁面或控制上的根因。EM01第3000步不是停止前3160步，不能把其K≈0.01431与最后K≈0.006773当同一检查点。EM02的冻结RF可正常求解，仍不消除其20.72kW能量不闭合。

所有求解沿用相同辅助网格、边界、线圈驱动与峰值约定，仅替换同温度下σ(T)。残差约5e-14。电流扫描按线性RF的I²缩放，不能宣称48次独立非线性稳态计算。两表在300K以下均采用端值截断；保存场略低于300K的单元数已列出，最低约299.87K，不支持“高温越界导致2000A”的说法。

## 3. UDF审计与修复优先级

见下方自动提取的文件/行号表。数组NN和带宽配置足够当前固定网格；23个槽位0–22和两条UDS存储检查存在。begin_c_loop_int、仅流体区积分、C_VOLUME补乘一次2π与独立RF重构相互吻合。当前EM严格检查97/3664/8461单元，因此不能直接用于加密网格。

μ0=4πe-7，ω=2π×1.76MHz。Bz=∂rA+A/r、Br=-∂xA；峰值约定E=-iωA。径向力中A/r项在Re[-iA A*]里严格为零，所以代码FRAD没有显式A/r项，不构成漏项。轴向力负号与Br=-∂xA抵消。0.5时间平均因子在q和力中均存在。线圈3/vol为三匝单位峰值电流密度归一化，vol由截面积积分得到；真实硬件匝数仍需装置资料。

P0：STOP仅锁定bad90，源回调随后返回0，并不保证Fluent自行停止；外部CSV停更检测必须保留。P0：unit90下限明确包含2000A条件，并非数组越界报错。固定电流模式也仍受此检查，放宽前先拆分“负载有效性”与“电流上限”两项诊断，记录请求电流和实际电流；本轮不改上限。

P1：原Cp/H分别线性插值会使分段dH/dT不等于Cp，数学问题成立。建议保留所有Cp节点，用分段线性Cp的解析积分重建H，并统一Tref；这会改变原H曲线，必须先报告节点偏差、再单变量重启长跑，不直接发布。NASA热力学数据不提供σ；输运交叉核对必须有独立模型与碰撞数据。

P1：EM每8步刷新、q每步松弛且增长限幅，因此P7和P20在过程中不必相同。不能用P7闭合替代实际P20原生收支。P1：相邻辅助网格边界的中心差分存在潜在索引风险，但当前几何保护将实际单元限制在内部；加域或换网格前必须显式边界检查。r→0轴条件不意味着任意近轴网格都已验证。

P2：输出Hout_pos只记录正向对流焓，不是净总能量；原生HEAT_FLUX还包含其他能量贡献，不能拿它直接称纯焓。旧物性只接受T，不能自行随局部绝压变化；10kPa与0.1atm相差1.325%，不能在无原下载数据时宣称原表的确切压力。

## 4. 能量路径与热源指纹

G0AR壁损4038.139W，C90FullR为14378.866W，分别占14.956%和47.930%。区18分别贡献4038.139/14378.858W，区19仅约1.3e-6/0.00724W。区18不能仅凭编号就称为炬管壁：还需按面坐标分段，才能区分炬管与后腔。此结果已排除“另一个壁面区贡献了大部分损失”的猜想。

原生出口按流向拆分的净热流见表；正向和反向部分不能当作单独的纯对流焓，也不能证明回流产生了几kW额外冷却。最可能的壁损差来源依次为壁温/物性/湍流闭合组合、热源空间与流动停留路径、出口边界对循环的耦合影响。排序是实验优先级，不是已辨认的因果结论。

峰值/662mm比2.078与4.289，提示应检查衰减区段；现有轴向线图只提供关联，无法从单条曲线分辨导热、湍混和掺混贡献。Re、y+、μt/μ必须从壁面与保存字段提取，当前不能仅凭低压低流量宣布标准kε无效。AKN不能当作现成可切换的Fluent选项，未核对实现前不安排“直接选择AKN”计算。

## 5. 下一轮最小三组耦合实验

优先1：BF600。父场C90FullR/resumed400，同包原源码，仅将出口回流总温300→600K；新ASCII目录、单计算进程，至少5000步，不覆盖父场。与原场比较净边界能流、正反向质量/焓、五点T、25mm焓、壁热流和K。600K是敏感性扰动而非真实环境标定；新增回流输入能量必须单列。若差异显著，之后再做外域延长，不混入本组。

优先2：TRANSPLANT27。父场G0AR，保留LTE/层流/壁面，关闭RF力反馈，只把热源换成C90FullR检查点冻结qJ形状，离散归一到27kW；同网格按单元身份和坐标双重核验映射。新试稿双源成对保存，先检查积分再至少5000步。目的隔离源形状；不是完整EM模型。与G0AR比较CDF、壁损、远场与焓。

优先3：LAM_ORIG。父场C90FullR，保留原物性/壁温/30kW，但关闭湍流；为隔离输运，冻结相同父场qJ及洛伦兹力，不在线刷新RF，至少5000步。力和热均需各自守恒映射。先与父场比较，再考虑同源热场下分别改变Cp/H或壁温；不能一次替换全套闭合。

共同筛选：每1000步保存配对场与原生报告；质量差≤入口1e-4、热差≤目标0.5%、末1000步关键量跨度≤0.5%，并做独立同源重启5000步。以上是本轮建议的工程筛选阈值，不是实验验证标准；必须同时看场、残差和检查点差。遇STOP、CSV停更、Tmax>16000K或场非有限立即停止保存。主电磁电流>800A报警并停存诊断；因此完整LTE组若触发不能称为跑完。初始过渡热差可以很大，若要求>0.5%立即停，则只适用于合格热态重启筛查，会阻止冷态点火；二者不能使用同一规则。

## 6. 冷态高斯点火与稳定化方案

qign=Pign×exp[-(x-x0)²/(2sx²)-r²/(2sr²)]/Σcells(w dV)，仅在活跃流体区、以实际轴对称体积归一；加截断时重算分母。分别存qRF、qign、qtotal，Pign积分必须等于命令功率。x0、sx、sr、Pign待扫描，不把51–84mm候选范围当验证结果。

从300K启动必须修改旧hot-start guard为明确点火阶段状态机，不能直接用现有C90冷算。物理点火能量Eign=∫Pign dt只有真实瞬态时间步才有意义；稳态迭代号不是秒，只能记录每步功率，不能宣称点火能量。先种子建立导电区，再固定电流投入RF，逐级释放σ反馈与功率控制；负载过小时不得反向追功率把电流推到上限。

淡出按有界平滑曲线，持续记录种子占比。Pign=0后独立长跑与新进程重启合格才算无种子维持。源淡出失败保留现场，不用永久辅助热源补救。点火/熄火支路不重合只证明当前离散模型及控制路径存在迟滞；要称E–H物理迟滞，须排除控制、步长、初值、网格依赖并验证感性/容性耦合模型，现有仅感性矢势模型不能据此证明E–H转变。

## 7. 物性核验与边界矩阵

保留西安交大工作基线，索引原下载文件、气体组成、表压、单位、参考焓。逐节点检查正值、分段斜率和端值截断；σ随温度不必全局单调，不能把非单调直接判错。现有300–15000K节点的符号检查附CSV。外源仅抽查热力学与可明确溯源的输运，不整表替换。

全矩阵候选包括：回流300/600K和延长外域（分开试验）；Q01/冻结RF热源；层流/标准kε/经核验的低Re实现；原表/LTE；原壁温/QWall；Cp-H原插值/积分一致版本。按上述三组先辨因，不进行盲目全组合。改变回流温度或辐射时不能以补274K为目标函数。

## 8. 直接回答五个问题

1）14.38kW壁损的因果尚未确定，优先检查闭合与壁面、源形状、开放边界循环；三组单变量实验分别覆盖回流、源形状和湍流。
2）本轮同温度换σ表只改变所需电流几个百分点；高电流与演化后的空间热场更相关。先记录K、导电体积与线圈场重叠、实际RF刷新时刻，再讨论电流上限。
3）优先审计STOP后源归零、硬编码负载阈值、P7/P20时序、Cp/H一致性及固定网格边界保护；未发现可由现有证据支持的固定2π或0.5量级错误。
4）高斯源独立归一、独立记账、最终归零，真实瞬态才能统计焦耳能；迟滞不能单独证明E–H机制。
5）只选三组：BF600、TRANSPLANT27、LAM_ORIG。它们尚未执行，本轮交付的是新的冻结场实验和可审查方案，不以计划冒充完成的CFD。

## 9. 外部依据与范围

[COMSOL峰值相量与时间平均](https://www.comsol.com/support/learning-center/article/handling-complex-valued-numbers-and-problems-in-the-frequency-domain-45121)用于核对0.5因子；[Fluent压力出口定义](https://www.afs.enea.it/project/neptunius/docs/fluent/html/ug/node244.htm)用于核对回流总温与方向的区别。后者为历史公开文档，具体242界面仍以实际回读为准。文献模型比较沿用v1.4.0原文审查，不增加新的实验吻合声明。
'''
(D/'REPORT.md').write_text(text,encoding='utf8')
body=''
for para in text.split('\n\n'):
 tag='h1' if para.startswith('# ') else 'h2' if para.startswith('## ') else 'p'
 body+=f'<{tag}>'+html.escape(re.sub(r'^#+ ','',para)).replace('\n','<br>')+f'</{tag}>'
for title,name in [('冻结温度交叉RF求解','frozen_crossover.csv'),('热损路径指纹','thermal_fingerprints.csv'),('径向源累计份额','source_radial_cdf.csv')]:body+='<h2>'+title+'</h2>'+table(name)
for name in ('frozen_crossover.png','radial_cdf.png'):
 shutil.copyfile(O/name,D/name);body+=f'<figure><img src="{name}"><figcaption>新计算；冻结场或保存场积分，不是新的耦合稳态解</figcaption></figure>'
audit=[]
for rel in ('src/udf/c90_full_inlet/main_udf.c','src/udf/c90_full_inlet/air_property_0_1atm.c'):
 for i,line in enumerate((R/rel).read_text().splitlines(),1):
  if any(k in line for k in ('unit90>P90','drive[id]*=','FRAD)=','FAX)=','unit90+=','qu=prev','peak<4550','*h =','cp_value =')):audit.append(dict(file=rel,line=i,code=line.strip()))
(D/'code_locations.json').write_text(json.dumps(audit,indent=2),encoding='utf8');body+='<h2>源码审计定位（v1.4.0）</h2><pre>'+html.escape(json.dumps(audit,ensure_ascii=False,indent=2))+'</pre>'
(D/'REPORT.html').write_text('<!doctype html><meta charset="utf-8"><title>ICP 后续研究</title><style>body{max-width:1200px;margin:40px auto;padding:20px;font:17px/1.8 Microsoft YaHei,sans-serif;color:#183e50}table{font-size:12px;display:block;overflow:auto;border-collapse:collapse}td,th{border:1px solid #abc;padding:6px}img{max-width:100%}pre{white-space:pre-wrap;font-size:13px}@media print{body{font-size:12px}h2{break-before:auto}figure{break-inside:avoid}}</style>'+body,encoding='utf8')
for p in O.iterdir():
 if p.suffix in ('.csv','.json'):shutil.copyfile(p,D/p.name)
print('Research report written',D)
