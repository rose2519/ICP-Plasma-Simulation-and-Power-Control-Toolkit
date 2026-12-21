"""Build the complete Chinese HTML research report from audited saved fields."""
from post import *
from extra import benchmarks,properties
from convergence import mesh_study,checkpoint_stability,compare_saved,restart_differences
from flowfig import flowplots,holdout_figures
from property_compare import comparison as compare_properties
from frozen_rf import run as frozen_rf_study
from physical_figures import geometry_figure,source_integrals,electromagnetic_profiles
from residuals import residual_plots
from inlet_effect import compare_inlet
import argparse,html,shutil
def display(value,key):
    if value is None or value=='':return '—'
    if isinstance(value,str) and len(value)<24 and 'sha' not in key.lower() and re.fullmatch(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?',value):value=float(value)
    if isinstance(value,(float,np.floating)):
        if key.startswith(('Fr_','Fx_')) and abs(value)<1e-20:return '≈0'
        return f'{value:.6g}'
    return str(value)
def table(rows,cols):
    if not rows:return '<p>本项没有可用的已存盘数据。</p>'
    return '<div class="scroll"><table><thead><tr>'+''.join('<th>'+html.escape(title)+'</th>' for k,title in cols)+'</tr></thead><tbody>'+''.join('<tr>'+''.join('<td>'+html.escape(display(row.get(k,'—'),k))+'</td>' for k,title in cols)+'</tr>' for row in rows)+'</tbody></table></div>'
def pick(label):
    folder=ROOT/label
    if not folder.exists():folder=ROOT.parent/'Chamber15'/label
    if not folder.exists():return None
    for name in ('resumed400','m18_p30000','step5000'):
        if (folder/(name+'.txt')).exists():return load(folder/name,label)
    paths=sorted(folder.glob('step[0-9]*.txt'),key=lambda p:int(p.stem[4:]))
    if not paths:paths=sorted(folder.glob('checkpoint[0-9]*.txt'),key=lambda p:int(p.stem[10:]))
    if paths:return load(paths[-1].with_suffix(''),label)
    return None
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--draft',action='store_true');args=ap.parse_args()
    labels=['G0A','G0AR','G1','G1R','G2','G2R','EM01','EM02','EM03','C90Full','C90FullR','EFullLTE','P90M20','P70M20','P70M20A','EMRepro','PRepro']
    data=[d for label in labels if (d:=pick(label)) is not None];by={d['name']:d for d in data}
    checks=checkpoint_stability([label for label in labels if (ROOT/label).exists() or (ROOT.parent/'Chamber15'/label).exists()]);screens={r['case']:r for r in checks}
    inventory=[]
    for label in labels:
        folder=ROOT/label
        if not folder.exists():folder=ROOT.parent/'Chamber15'/label
        if not folder.exists():continue
        hist=folder/'c90.csv';history=list(csv.DictReader(hist.open())) if hist.exists() else []
        failed=any((folder/f).exists() for f in ('ERROR.txt','stopped.cas.h5','failure.cas.h5'))
        completed=(folder/'step5000.txt').exists() or (folder/'resumed400.txt').exists()
        inventory.append(dict(case=label,status='异常停止' if failed else '步段完成' if completed else '计算中',effective_records=len(history),saved_checkpoint=by[label]['stem'].name if label in by else '无有效检查点',passed_numeric_screen=screens.get(label,{}).get('passed_numeric_screen',False)))
    writecsv(OUT/'run_inventory.csv',inventory)
    if not args.draft:
        running=[r['case'] for r in inventory if r['status']=='计算中']
        assert not running,'Final report refused while cases are still running: '+', '.join(running)
        for accepted in ('G0AR','C90FullR'):
            assert screens.get(accepted,{}).get('passed_numeric_screen',False),'Required accepted baseline missing or failed: '+accepted
    rows=[d['metric'] for d in data];keys=list(dict.fromkeys(k for r in rows for k in r));writecsv(OUT/'metrics.csv',[{k:r.get(k,'') for k in keys} for r in rows])
    primary=[by[n] for n in ('G0AR' if 'G0AR' in by else 'G0A','G1R' if 'G1R' in by else 'G1','G2','G2R') if n in by]
    normal=by.get('C90FullR',by.get('C90Full'));refined=by.get('G2R',by.get('G2',by.get('G1',by.get('G0A'))))
    figs=properties()+compare_properties()+benchmarks(primary)+mesh_study(primary)
    if normal:figs+=frozen_rf_study(normal['stem'])+electromagnetic_profiles(normal)
    inlet_rows=[];inlet_delta={}
    if normal:
        inlet_figs,inlet_rows,inlet_delta=compare_inlet(normal);figs+=inlet_figs
    figs+=histories(data)+residual_plots(data)+meshes([by[n] for n in ('G0A','G1','G2') if n in by])
    plotcases=[d for d in [by.get('G0AR',by.get('G0A')),refined,normal] if d is not None]
    unique={d['name']:d for d in plotcases};plotcases=list(unique.values())
    if plotcases:figs+=geometry_figure(plotcases[0])+source_integrals(plotcases)
    figs+=profiles(plotcases)+flowplots(plotcases)+holdout_figures(data)
    for d in plotcases:figs+=maps(d)
    for name in ('P90M20','P70M20A'):
        if name in by:figs+=maps(by[name],['Temperature','Applied_heat','Pressure','Enthalpy'])
    for name in ('EM01','EM02','EM03','EFullLTE'):
        if name in by:figs+=maps(by[name],['Temperature','Applied_heat','Lorentz_radial','Lorentz_axial'])
    # All figures use unique filenames. A second source list links every chart to the actual field.
    figs=list({v[0]:v for v in figs}.values());(OUT/'figures.json').write_text(json.dumps(figs,ensure_ascii=False,indent=2),encoding='utf8')
    source_rows=[]
    restart_rows=restart_differences(data)
    for d in data:
        p=d['stem'];source_rows.append(dict(case=d['name'],checkpoint=p.name,case_path=str(p)+'.cas.h5',data_path=str(p)+'.dat.h5',case_sha256=hashlib.sha256(Path(str(p)+'.cas.h5').read_bytes()).hexdigest(),data_sha256=hashlib.sha256(Path(str(p)+'.dat.h5').read_bytes()).hexdigest(),passed_numeric_screen=screens.get(d['name'],{}).get('passed_numeric_screen',False)))
    writecsv(OUT/'field_sources.csv',source_rows)
    P=[];toc=[]
    def section_header(title):
        anchor='s'+str(len(toc)+1);toc.append((anchor,title));P.append(f'<section id="{anchor}"><h2>{html.escape(title)}</h2>')
    def end():P.append('</section>')
    def para(text):P.append('<p>'+text+'</p>')
    def figure(file,title,caption=''):
        count=sum(1 for p in P if '<figure' in p)+1
        P.append(f'<figure><h3>图 {count} · {html.escape(title)}</h3><a href="{file}"><img loading="eager" src="{file}" alt="{html.escape(title)}"></a><figcaption>{caption}</figcaption></figure>')
    def group(predicate,caption):
        for filename,label,key,unit in figs:
            if predicate(filename,label,key):figure(filename,label+' · '+key,caption)
    section_header('01　研究结论与成果边界')
    para('本报告整理 v1 单温空气 ICP 风洞模型的入口修订、指定热源与电磁反馈两条路线、长期迭代、局部网格加密和文献对标。入口取左侧全截面平均进气：这是用户于 2026-12-21 转述的组会决定，理由为实体窄缝带入射角。该工程近似在本研究中予以接受；其余模型假设仍分别检验。')
    para('<b>最关键的区别：</b>Q01 使用指定热源，并非仅改了入口。它正常求解流动和能量，但不联立 RF 反馈，洛伦兹力为零。Yu 2014 本身也采用这类有效热源方法。另一路电磁模型则计算温度—电导率—矢势—焦耳热—洛伦兹力反馈。两种路线分别交付证据，不能用同一“已复现”结论覆盖。')
    if refined:
        m=refined['metric'];ok=screens.get(refined['name'],{}).get('passed_numeric_screen',False)
        para(f'当前细网格保存结果为 <b>{refined["name"]} / {refined["stem"].name}</b>，流体单元 {m["fluid_cells"]:,}，峰温 {m["Tmax_K"]:.2f} K，662 mm 近轴 {m["Tnear_x662_K"]:.2f} K，五点 RMSE {m["T662_RMSE5_K"]:.2f} K，{m["T662_in_bar"]}/5 点落入 Fujita 2008 原图误差棒。数值初筛结果：<b>{"通过" if ok else "未通过 / 尚未结束"}</b>。这是离散模型的数值结果，不能代替物理模型验证。')
        para(f'细网格同场原生能量差约 {m.get("native_heat_gap_W",m["heat_gap_W"]):.4g} W。即使落在本轮0.5%的初筛窗口内，也未达到原网格基准的严格闭合程度；细网格包作为敏感性研究检查点提供，不标为严格稳态或网格无关结果。')
    if normal:
        m=normal['metric'];para(f'原 C90 仅改入口的电磁路线保存于 <b>{normal["name"]} / {normal["stem"].name}</b>：峰值电流 {m["current_peak_A"]:.3f} A，峰温 {m["Tmax_K"]:.2f} K，662 mm 近轴 {m["Tnear_x662_K"]:.2f} K。该路线保留原物性与 30 kW 功率，适合作为“只改入口”的因果对照；与 27 kW、LTE 物性的 Q 系列存在其他模型差异。')
    para('报告中的失败、振荡、误差棒以外的点和网格依赖均保留。达到 5000 步仅表示完成最低长跑段；温度曲线接近文献、残差较小或总功率达到设定值，都不足以单独判定验收。')
    if screens.get('G0AR',{}).get('passed_numeric_screen',False):para('正式可续算的指定源基准交付为 <b>G0AR 原网格重启场</b>，保持Q01原网格的文献对照和严格可重复性；中/细网格另包提供，并分别标注是否通过数值初筛。原网格更接近某个实验指标不等于其离散误差更小，网格选择不能以拟合实验为准。')
    overview=[dict(r,T662_RMSE5_K=r['T662_RMSE5_K'] if abs(r['inlet_kg_s']-.0018)<1e-7 and abs(r['target_W']-27000)<1 else '—') for r in rows]
    P.append(table(overview,[('case','试验'),('checkpoint','保存场'),('model','热源模型'),('fluid_cells','流体单元'),('target_W','目标 W'),('Tmax_K','峰温 K'),('Tnear_x662_K','662 mm近轴 K'),('T662_RMSE5_K','五点 RMSE K')]))
    para('五点距离指标只在1.8 g/s、27 kW条件下列出，其他工况显示“—”。未收敛EM场的距离也不能作验收；严格逐点误差表仅列同工况指定源对照。')
    end()
    section_header('02　证据来源、工况与试验谱系')
    para('唯一状态入口为主仓 docs/CURRENT_STATUS.md。本轮接手 HEAD 6fe75cd，分支 codex/chamber15-single-temperature，29 个提交、25 个标签；v1.3.0 是原热态基线。QWallR 是本轮指定源父场。所有新计算使用独立 ASCII 目录、Fluent 2024 R2、2D 双精度、一个计算进程，重新编译两份源码，不复制 libudf。没有覆盖 v0、朋友交付原件、原网格或已交付场。')
    para('共同入口为 300 K、总流量 0.0018 kg/s，两个质量入口原网格保存值分别 0.000232 和 0.001568 kg/s，总压力环境由 10,000 Pa 绝压出口与操作压力 0 定义。全截面面积约 π×0.0375² m²。面积分配保证平均轴向质量通量一致；没有另加旋流或窄缝入射角速度分量。该简化不等于解析真实带角度狭缝的三维动量结构。2.0 g/s 工况另行标注。')
    conditions=[]
    for d in data:
        m=d['metric'];em=m['model']=='em';dep=m['target_W'];panel=90 if abs(dep-30000)<1 else dep/300
        historical_property=hashlib.sha256((d['stem'].parent/'air_property_0_1atm.c').read_bytes()).hexdigest()=='2b44c2482acf728c6f06acbf16e70c20a0fcfedd6bcbce617fe831b86498c828'
        conditions.append(dict(case=d['name'],flow=1000*m['inlet_kg_s'],panel=panel,dep=dep/1000,eta=dep/(panel*1000),model='RF反馈' if em else '指定源',viscous='k–ε' if d['params'].get('viscous') in ('rans','original') else '层流',properties='历史原表' if historical_property else '10 kPa LTE',frequency='1.76 MHz' if em else '不参与热源求解'))
    P.append(table(conditions,[('case','组别'),('flow','实际进气 g/s'),('panel','面板 kW'),('dep','沉积 kW'),('eta','η'),('model','热源模型'),('viscous','流动闭合'),('properties','物性'),('frequency','RF频率')]))
    para('输入、源码、父场、输出 SHA-256 在 field_sources.csv 与每组 manifest 中逐一对应。Yu 2014 的装置频率为1.78 MHz；其热源模型不直接使用频率。项目电磁路线使用1.76 MHz，若与2014作电磁比较仍保留该差别。')
    group(lambda f,l,k:l=='geometry','轮廓和线圈边界来自本机保存 case；热源阴影仅标指定源的51–84 mm支撑区。箭头示意全截面平均进气，并非实体狭缝角度的三维解析。')
    para('G0 是迭代前网格质量查询路径错误；P90M20 首次启动曾因排队脚本误用 queue.py 文件名、遮蔽 Python 标准库而等待，未启动 Fluent。二者已纠正，未把失败现场或等待过程计入有效步数。')
    if normal:
        P.append(table(inlet_rows,[('case','C90入口对照'),('Tmax_K','峰温 K'),('Tnear_x662_K','662mm近轴 K'),('current_peak_A','峰值电流 A'),('qpeak_r_mm','热源峰r mm'),('wall_loss_W','壁损 W'),('backflow_kg_s','反向质量 kg/s')]))
        para(f'直接回答“是否只是改进气”：在原C90模型中，单独改入口使662 mm近轴温度变化约 {inlet_delta["Tnear_x662_K"]:+.2f} K，峰温变化约 {inlet_delta["Tmax_K"]:+.2f} K。Q01达到约5300 K的结果因此不能全部归因于入口修订；热源空间分布、物性及流动闭合也发生了变化。本轮未把这些因素混写成一个进气效果。')
        group(lambda f,l,k:l=='inlet_effect','父场是经SHA256核对的v1.3.0不可变交付场；子场是原模型仅改变入口后的保存场。这个比较不使用Q01的指定热源。')
    end()
    section_header('03　两套热源模型与控制方程')
    para('流体求解稳态轴对称质量、轴向和径向动量、能量方程。指定源路线采用层流；C90 直接对照沿用 standard k–ε 与原壁面处理，不能等同于 Yu 2019 的 AKN 低雷诺数模型。全域单温模型把电子、平动、转动、振动温度合为 T。未求解独立组分输运、有限速率反应、电子能量和体辐射。')
    para('<b>指定热源：</b>在 0.051≤x≤0.084 m、r&lt;0.0375 m 内，q*=C(1−r/R)，其余为零，C=P<sub>dep</sub>/∫(1−r/R)dV。连续解析归一化积分为 πLR²/3；离散实现逐单元轴对称积分后重新归一化。离散 q 最大值和源边缘位置因此会随网格改变，但总积分保持 27 kW。实际施加源 UDM20 对 UDM7 作数值松弛和局部增长限幅，稳态时两者一致。')
    para('原PDF第934页式(4)的动量方程无洛伦兹体力项，式(5)的能量方程含加热源S<sub>j</sub>；这与第932页的有效热源描述相互印证。Q01的电导率UDM0在该路线中只是热态诊断，不决定指定源空间分布。因此温度接近论文不能验证RF、电导率反馈或洛伦兹力实现。')
    para('指定源的有效诊断仅取流体区12，清零也针对该区UDM；固体区10/11以及未启用的UDS可能保留父场的电磁存储。这些继承数据均不作为Q01电磁输出。报告的全部物理云图与剖面按有效流体区取数。')
    para('指定源在51–84 mm内轴向均匀，因此不存在唯一物理轴向峰位置；单元argmax给出的x坐标会受最近轴单元位置影响。其功率质心和完整支撑区比单个峰单元更有意义。电磁路线的空间峰值则是另一种求解结果，需独立讨论。')
    para('<b>电磁反馈：</b>采用 exp(+iωt) 峰值相量，E<sub>θ</sub>=−iωA<sub>θ</sub>，J<sub>θ</sub>=σE<sub>θ</sub>，B<sub>x</sub>=∂A<sub>θ</sub>/∂r+A<sub>θ</sub>/r，B<sub>r</sub>=−∂A<sub>θ</sub>/∂x。q<sub>J</sub>=½Re(JE*)；F<sub>r</sub>=½Re(JB<sub>x</sub>*)，F<sub>x</sub>=−½Re(JB<sub>r</sub>*)。所有力云图单位 N/m³，不能写成单元力 N。相量均为峰值，½ 系数不能省略。')
    para('RF 求解使用项目既有轴对称复矢势辅助网格，不是打开两个 Fluent UDS 输运方程。两 UDS 作为实虚矢势存储，输运开关关闭；每 8 个 adjust 回调更新电磁负载。单位电流热功率系数 K=∫q<sub>1A</sub>dV，峰值电流 I=√(P<sub>dep</sub>/K)。因此总功率是工况输入，而空间分布与所需电流由耦合结果决定。此方法也不等于真实电源、阻抗匹配和线圈电路联合求解。')
    para('本项目辅助RF域约为x=−120至960 mm、r≤480 mm，流体域为x=0至816 mm、最大r=375 mm；Yu 2019给出的辅助域约为x=−120至360 mm、r≤206 mm。边界截断与插值方式并不相同，本轮冻结σ细化保持项目辅助域不变，不能同时证明远场截断已无影响。')
    para('轴对称 Fluent C_VOLUME 和面通量按单弧度口径储存，独立积分仅补乘一次 2π。轴向力积分可解释为轴向总力；径向标量积分仅表征收缩强度，周向对称后的真实横向矢量合力为零。指定源组的力为模型设为零，不能把“零云图”解释为装置没有洛伦兹力。')
    end()
    section_header('04　物性、焓参考与壁面模型')
    para('Q 系列采用固定 10 kPa 的 11 组分平衡空气表，N₂:O₂=0.79:0.21 摩尔比。表由 Mutation++（提交 40267651f7057609f8b1e9fb9de9b0764befc9a1）、NASA9 与 Chapman–Enskog 输运生成，温度 300–16000 K，间隔 50 K；热导率包含平衡反应贡献。密度和焓与独立 Cantera NASA9 平衡计算最大相对差约 1.17×10⁻⁵；实际 C 回调 630 点的 dH/dT 与 Cp 最大相对差约 4.09×10⁻⁹。此核对不证明输运数据库与所有非平衡实验完全相符。')
    para('焓采用端点 Cp 为导数的三次 Hermite 插值，返回 Cp 为同一插值焓的解析导数。UDF 以 H(T)−H(Tref) 返回 Fluent 焓。表的 H(300 K)=0；具体场的焓参考还取决于 Fluent 材料参考温度，故本报告显示“Fluent 参考焓”，与论文光谱推导比焓比较时保留静焓/总焓、化学参考态与平均定义的差别。电导率没有人为低温下限；低温点火没有在本轮验证。')
    para('密度随局部温度更新，但平衡组成按固定 10 kPa 建表，不随局部静压重新平衡。主场超压幅度与 10 kPa 的比值可用压力图检验该近似；强压缩或不同出口压力工况不能不经评估直接复用本表。')
    para('原 C90 直接对照使用历史原物性，以严格保留“只改入口”的干预。历史表的气体身份、输运适用性及 Cp/H 一致性仍有未决问题，不能将其与已独立核对的 LTE 表混称为同一物性版本。它的作用是验证原模型响应与追溯性。')
    para('本轮另按原回调的分段线性焓解析斜率核对 Cp：每个区间抽取11个内点，300–16000 K 范围的最大 |(dH/dT)/Cp−1| 约14.29%。这首先是插值回调一致性问题，不等于某一个温度场具有14.29%误差，也不据此猜测旧表气体成分。原 C90 仅改入口组保留原回调以维持单因素对照，未悄悄修表。')
    para('QWall 边界近似 Yu 2014 §2.3：炬壁发射率 ε=0.3、辐射平衡温度上限 1500 K；腔壁 300 K；过渡壁按相邻气体是否高于 500 K 分段。实现用局部单元至壁面的法向距离估计导热，并求与 εσ<sub>SB</sub>T<sub>w</sub>⁴ 相平衡的壁温。它属于论文边界的一种离散闭合，并非完整固体导热、冷却水与辐射传输联立；细化近壁单元会影响该闭合。')
    group(lambda f,l,k:l=='physics','数据源：实际两份 C 物性表与 mpp_reference.csv。固定压强平衡物性仅说明本模型输入；不根据曲线猜测旧表的气体身份。')
    end()
    section_header('05　长跑、异常与干净重启验收')
    para('每组固定参数独立至少运行 5000 步；异常保护可以提前终止并保存证据。原生收支在同一保存场后导出，温度与力从 case/data 成对读取。CSV 在 adjust 回调中写入，最后记录对应求解更新前状态，存盘则在当前步完成后执行。不能把 CSV 末行的所有量当作同一保存场的精确值。')
    para('本轮数值初筛由 agent 提出：≥5000 步、末千步峰温/最大轴速/反向流/实际热功率相对跨度&lt;0.1%、质量净差&lt;入口的0.1%、原生能量差&lt;目标功率的0.5%，并检查连续保存剖面与干净重启。该筛选不是用户规定的物理验收规格。严格的物理验证还依赖边界、物性、文献测量定义和网格敏感性。')
    P.append(table([dict(case=r['case'],checkpoint=r['checkpoint'],passed=r['passed_numeric_screen'],failed=r['failed_or_interrupted'],mass_pct=100*r['mass_relative_gap'],energy_pct=100*r['energy_relative_gap'],span=max(r['last1000_span_pct'].values())) for r in checks],[('case','组别'),('checkpoint','审查场'),('passed','初筛通过'),('failed','异常/中断'),('mass_pct','质量差 %'),('energy_pct','能量差 %'),('span','末窗最大跨度 %')]))
    para('EM01 在 3160 条有效记录后因负载不支持（所需电流约 2000 A）终止，stopped 场中的源函数已受保护归零，不能当作一个 27 kW 稳态场。报告仅展示其最后有效检查点的诊断图，并明确是失败过程。EM03、EM02 等试验的最终状态以表和 ERROR/日志为准。源码哈希核对、独立重新编译和重启差异表与异常现场同时保留。')
    if 'EM02' in by:
        m=by['EM02']['metric'];para(f'一个重要的反例是 EM02：保存峰温约 {m["Tmax_K"]:.1f} K，与论文计算峰12133 K仅差约 {abs(m["Tmax_K"]-12133)/12133*100:.2f}%，但同场原生能量差约 {abs(m["heat_gap_W"])/1000:.2f} kW，占目标功率约 {abs(m["heat_gap_W"])/m["target_W"]*100:.1f}%。因此不能以峰温看起来接近作为验收依据。')
    P.append(table(inventory,[('case','试验'),('status','执行状态'),('effective_records','有效记录数'),('saved_checkpoint','图表检查点'),('passed_numeric_screen','数值初筛通过')]))
    P.append(table(restart_rows,[('parent','父试验'),('restart','独立重启'),('identical_source_pair','两份源同哈希'),('T_max_abs_K','全场最大温差 K'),('T_volume_RMS_K','体积RMS温差 K'),('T662_profile_max_abs_K','662mm剖面最大温差 K'),('U_max_abs_ms','全场轴速差 m/s'),('P_max_abs_Pa','全场压差 Pa')]))
    para('上表比较同一网格父场与重启末场，保留全流体单元最大差与体积RMS差，不能只看峰温相同。中/细网格若仍有后腔漂移或局部壁温闭合切换，该差值会直接显示，不能称为干净重启完全重合。')
    group(lambda f,l,k:k=='history','曲线为本图对应检查点之前的完整有效 adjust 记录；阴影为末 1000 条。未通过者仅作稳定性诊断。')
    group(lambda f,l,k:k=='Scaled residual history','仅绘制实际记录的残差，不补造缺失过程。横轴为Fluent全局迭代数，非物理时间；不同网格与方程的残差标度不能直接当作物理误差比较。零旋流残差不在对数轴上伪造下限。')
    end()
    section_header('06　局部加密与离散误差')
    para('G0A 原网格 8461 流体单元（总单元 12222）；G1 在炬区 x&lt;255 mm、r&lt;43 mm 与后腔热核 234&lt;x&lt;690 mm、r&lt;77 mm 两个区域作 hanging-node 加密，G2 对同一区域再加密。入口、流量、总热功率、物性与壁温闭合保持相同。G2 新增运行前提检查，未改变物理源函数。为兼容继承报告定义，保留历史 UDM 显示名，实际物理含义以下标与本报告槽位表为准。所有加密从前级热态映射，随后独立长跑；G2R 为新进程同哈希源码复验。')
    meshfile=OUT/'mesh_metrics.csv'
    if meshfile.exists():
        with meshfile.open(encoding='utf-8-sig') as f:meshrows=list(csv.DictReader(f))
        P.append(table(meshrows,[('case','网格'),('fluid_cells','有效流体单元'),('active_total_cells','有效总单元'),('inactive_parent_cells','非活跃父单元'),('minimum_edge_mm','最小边长 mm'),('effective_h_mm','面积等效 h mm'),('Tmax_K','峰温 K'),('T662_at_r3mm_K','662mm,r=3mm K'),('first_cell_r662_mm','最近轴半径 mm'),('T662_RMSE_K','实验 RMSE K')]))
    para('Hanging-node 文件保留非活跃父单元区，细化后增加21/22等区号；它们不等于新增参与求解的流体区。功率、剖面和场指标只积分有效 zone_plasma（本批核对为区12），两入口为15/16。表中有效流体数、有效总数与包含父单元的文件总数分开给出。')
    para('最近轴单元半径随网格变化，因此同时比较统一 r=3 mm 的温度和公共径向范围的 L∞/RMS 差。局部非均匀加密不具备统一的细化比，边界闭合也含单元至壁距离；本报告不硬套 Richardson 外推或给出缺乏适用条件的 GCI。结论表述为“局部网格敏感性”，只有曲线与主要量趋于稳定时才可缩小相应离散不确定性。EM 的辅助网格未随 Fluent 流体网格同步加密，不能借此宣称 RF 离散已经无关。')
    group(lambda f,l,k:k in ('mesh','Grid profiles','Grid metrics'),'网格图仅显示流体区。最小正交质量和最大长宽比见各运行 mesh_quality.txt；源边缘与近轴采样误差随加密变化。')
    end()
    section_header('07　文献对标：662 mm 温度与焓')
    para('主对标为 Yu 等 2014 图12，空气、90 kW 面板、η=0.30、27 kW 净沉积、1.8 g/s、10 kPa、入口起算 x=662 mm。实验采用 Fujita 等 2008 图11 的五个原始标记和误差棒；Yu 2014 给出相同测量的坐标映射。r=0、8、16、24、32 mm 的原始温度约 5600、5500、5250、4800、4300 K。Yu 2014 重绘的第三个点约 15 mm、轴上棒约±200 K，Fujita 原图第三点16 mm、轴上±100 K，故两套读数分开保存。')
    para('论文计算线来自 Yu 图12 的数字化，不是实验连续真值。RMSE 同时报告五个实测点与 0–84 mm 的论文计算线；后者主要反映计算热核宽度的差异，不应与实验误差棒混为一个指标。最近轴单元值不是严格轴线外推，图表保留实际半径。')
    group(lambda f,l,k:k in ('Primary benchmark','Signed temperature errors','Enthalpy averages'),'实测误差棒取原始 Fujita 2008 矢量图；虚线是 Yu 2014 计算结果的读图数据。网格变化不重新拟合实验点。')
    bp=OUT/'benchmark_points.csv'
    if bp.exists():
        with bp.open(encoding='utf-8-sig') as f:points=list(csv.DictReader(f))
        P.append(table(points,[('case','组别'),('r_mm','r mm'),('experiment_K','实验 K'),('model_K','模型 K'),('bias_K','温差 K'),('error_percent','温差 %'),('within_bar','在原误差棒内')]))
    para('论文给出 25 mm 半径内平均比焓：计算 13.31 MJ/kg、实验 13.7±1.1 MJ/kg。本报告分别积分面积平均静焓与正向质量通量加权静焓，不能未经定义核对就选其中较接近的一个作为吻合证据。2009 年光谱推导焓也不是与所有工况直接互换的热流计读数。')
    end()
    section_header('08　文献对标：图13、图14与上游热点')
    para('图13的 90 kW 工况为 2.0 g/s、x=75 mm，测量电子温度；70 kW 工况为 2.0 g/s、x=110 mm，测量振动温度。图14 的 90 kW 近轴测量位于约 x=460 mm、约6010 K（读图近似±500 K）。本轮 P90M20 与 P70M20 各自采用对应 27/21 kW 沉积，不能拿 1.8 g/s 的 Q01 剖面代替。单温与 Te/Tvib 只在局部热平衡假设下作条件比较。')
    group(lambda f,l,k:l=='holdout','图中计算线由固定原 PDF 裁图重新数字化，标定和读图不确定性见 digitization_metadata.json。黑色测点保持原温度种类。')
    para('图15为 90 kW、1.8 g/s 的平动温度计算云图，论文轴上峰值 12133 K、x=84 mm。本轮检查全域峰值与位置，以及 84 mm 最近轴温度；比较图不把 Yu 2019 的“距壁3.5 mm热源峰”当成 Yu 2014 的温度峰。Yu 2014 的峰值本身也是模型计算而非直接实测，故这一差值不应称为实验温度误差。')
    P.append(table([dict(case=d['name'],Tmax=d['metric']['Tmax_K'],x=d['metric']['Tpeak_x_mm'],r=d['metric']['Tpeak_r_mm'],diff=d['metric']['Tmax_K']-12133) for d in primary],[('case','组别'),('Tmax','峰温 K'),('x','峰 x mm'),('r','峰 r mm'),('diff','相对论文计算峰差 K')]))
    para('Fujita 2009 的 70/90/110 kW 实验固定 2.0 g/s，光学测点为名义试件驻点上游5 mm；现有证据没有确认其相对本项目入口的绝对 x。可比较功率趋势和量级，不能擅自指定成460或662 mm。Yu 2019 是另一套四温、湍流与 RF 模型，1.76 MHz、30 kW 沉积；其约1.4×10⁹ W/m³ 与距壁3.5 mm 的焦耳峰，仅用于相同物理量、相同工况的条件讨论。')
    end()
    section_header('09　守恒、压力与流动机制')
    para('总能量使用流体一侧原生 Heat Transfer Rate 与 User Energy Source，不将双侧耦合壁重复相加。出口净热通量包含流出与回流；CSV 的 Hout_pos_W 只是正向出流近似焓通量，不能替代总能量收支。后腔体存在回流，净质量守恒与较大的反向质量循环可以同时成立。')
    para('本批出口回流温度继承300 K；出口反向质量与反向面积在指标表分别记录。它们是开放边界对热核的约束，不因净质量差很小就消失。局部网格比较没有同时完成后腔长度、出口位置和回流热边界的域独立性研究；这些仍属于模型适用范围。')
    group(lambda f,l,k:k=='Balances and backflow','指定源27 kW与 C90 30 kW分别核算。壁损、净出口热量和入口焓参考项之和应与同一保存场的实际体热源相闭合。')
    P.append(table(rows,[('case','组别'),('P7_W','原始热源 W'),('P20_W','实际热源 W'),('native_heat_gap_W','原生能量差 W'),('native_mass_gap_kg_s','原生质量差 kg/s'),('backflow_kg_s','出口反向 kg/s'),('wall_loss_W','壁损 W'),('Pmin_Pa','最小静压 Pa'),('Pmax_Pa','最大静压 Pa')]))
    para('压力图同时给出绝压和相对10 kPa超压，以免大基准掩盖几十 Pa 的空间差异。温度升高改变密度与轴向加速，扩张后腔的回流和剪切层控制热核展宽与壁面输运；电磁路线另有径向收缩与轴向力反馈。只凭压力范围与 Yu 2019 相近，不能证明洛伦兹力已正确求解，因为指定热源流动也会产生类似量级的压差。')
    group(lambda f,l,k:l=='mechanism','按单元中心分配至5 mm轴向箱后积分，保留总热功率与轴向力；不是严格面通量或壁面载荷积分。指定源与RF反馈的加热位置和分布差别可由累计曲线直接检查。')
    group(lambda f,l,k:k in ('Axial profiles','Velocity vectors'),'箭头直接来自保存单元的 U、V，经过空间分箱抽样；箭长缩放后显示。轴向曲线是邻轴单元中心序列，不虚构未解的精确轴线温度。')
    end()
    section_header('10　最终候选场：温度、压力、速度、焓与输运')
    para('每张云图上方为全后腔体视图，下方为炬内放大。轴向与径向坐标均为 mm；为兼顾可读性，图框纵横比例未必严格1:1。各图给出独立单位和色标，跨算例比较优先查看剖面对照与同量纲指标，不能仅按自适应色标的颜色深浅判断高低。')
    para('电导率云图采用对数色标，仅在显示时把低于1e-4 S/m的值压到最低色阶；求解器物性和积分没有施加该电导率下限。温度、压力及主要源项均作有限值与正温/正压检查。')
    group(lambda f,l,k:l in unique and k not in ('history','mesh','Velocity vectors','Scaled residual history'),'数据来自图题中明确标注的 case/data 成对保存场。全腔外缘375 mm，近轴热核与炬内热点均显示；小尺度差异以剖面数值表为准。')
    end()
    section_header('11　电磁场、洛伦兹力及失败过程')
    para('成功的电磁路线与未验收的诊断路线分开读。EM01/02/03 或 EFullLTE 的诊断图只表示相应检查点的瞬时迭代状态；未通过非线性收敛时，即使相量代数一致，也不能作为长期稳态力分布。较强松弛组的实际力会滞后于当次相量重建力，这一差异是数值迭代的一部分，只有稳定后才应趋近。')
    force_rows=[d['metric'] for d in data if d['metric']['model']=='em']
    P.append(table(force_rows,[('case','电磁组'),('checkpoint','检查点'),('current_peak_A','峰值电流 A'),('Fr_min_N_m3','最小Fr N/m³'),('Fr_max_N_m3','最大Fr N/m³'),('Fx_min_N_m3','最小Fx N/m³'),('Fx_max_N_m3','最大Fx N/m³')]))
    P.append(table(force_rows,[('case','电磁组'),('Fx_positive_integral_N','正向轴力 N'),('Fx_negative_integral_N','反向轴力 N'),('integrated_Fx_N','净轴力 N'),('Lorentz_work_diagnostic_W','机械功量级 W')]))
    audit=OUT/'em_algebra_audit.json'
    if normal:
        benchmarks([normal]) # writes a force/phasor audit; retain primary benchmark files below by rebuilding primary.
        if audit.exists():
            au=json.loads(audit.read_text(encoding='utf8'));P.append(table(au,[('case','组别'),('J_sigmaE_relative_error','J−σE相对范数'),('Joule_relative_error','焦耳热一致性'),('Fr_relative_error','径向力一致性'),('Fx_relative_error','轴向力一致性'),('phasor_integral_W','相量积分 W')]))
        benchmarks(primary) # restore primary benchmark figures and measured-point table.
        if audit.exists():audit.write_text(json.dumps(au,indent=2),encoding='utf8')
        with (OUT/'frozen_rf_refinement.csv').open(encoding='utf-8-sig') as f:rfrows=list(csv.DictReader(f))
        P.append(table(rfrows,[('level','每方向细化倍数'),('auxiliary_nodes','RF辅助节点'),('required_peak_I_A','峰值电流 A'),('linear_residual','线性残差'),('q_difference_vs_stored_relative','q体积加权相对差'),('Fr_difference_vs_stored_relative','Fr相对差'),('Fx_difference_vs_stored_relative','Fx相对差'),('Fx_integral_N','轴向总力 N')]))
        para('另固定保存电导率、保持辅助域边界不变，将 RF 网格每方向加密一倍。原辅助网格独立重构与保存 q、Fr、Fx 在舍入精度内一致，证明这组输出来自实际求解及明确的相量定义。细化后电流约变化0.48%，q的体积加权相对差约0.88%，径向力约2.17%，轴向力约12.25%；轴向总力的变化较小，但局部力分布敏感性仍不能忽略。这是冻结σ诊断，不是重新耦合流动后的细网格稳态结果，也不是RF网格无关证明。')
        group(lambda f,l,k:l=='rf_grid','固定原CFD温度/电导率，只比较RF离散。图中r≈34 mm是Yu 2019热源峰半径的条件参照，当前约r=16 mm，不能靠此次辅助网格细化消除径向偏移。')
        group(lambda f,l,k:l=='em_profiles','68/75/84 mm处的实存复相量幅值；力为时间平均体力密度。q同时依赖σ与E，不能把E峰位置等同于焦耳热峰；这些线图是模型输出，不是补造的实验剖面。')
        m=normal['metric']
        para(f'与Yu 2019图5/6作条件比较：该文径向力始终指向轴线，轴向力在第1–2匝间为正、第2–3匝间反向，径向峰与轴向峰绝对值之比约3.95。本场径向力范围 {m["Fr_min_N_m3"]:.3g} 至 {m["Fr_max_N_m3"]:.3g} N/m³，峰值比约 {m["Fr_to_abs_Fx_peak_ratio"]:.3f}；整体方向趋势相符，强度比例并未完全吻合。其焦耳峰约 {m["qmax_W_m3"]/1e9:.3f} GW/m³、r={m["qpeak_r_mm"]:.2f} mm，对照论文约1.4 GW/m³、r≈34 mm，仍明显靠轴。该文四温/AKN湍流与入口结构不同，不能把这些条件差值混作同模型实验误差。')
        para(f'本场 ∫(F<sub>x</sub>U+F<sub>r</sub>V)dV 的机械功量级诊断为 {m["Lorentz_work_diagnostic_W"]:.6g} W。UDF能量源只返回UDM20，本报告不把这个诊断量另混入规定热功率以凑收支。电场实虚部分的相对大小还依赖相量参考相位，故优先展示幅值并明确峰值定义，不用未统一相位的实虚比作为单独的物理验收指标。')
    group(lambda f,l,k:l in ('EM01','EM02','EM03','EFullLTE') and k in ('Temperature','Applied_heat','Lorentz_radial','Lorentz_axial'),'本页为诊断检查点，非推荐稳态交付。指定源组中对应力源是零；这里的非零力来源于单独的复矢势计算。')
    para('EM01 热源逐步向下游迁移、负载减弱并触及电流支持上限，是本轮必须保留的失败结果。不能提高支持上限、削弱保护或把某个过渡温度挑出来包装成复现。EM 辅助域边界、网格插值、原始/平衡物性、流动闭合和壁面处理都可能影响耦合稳定性；本报告只把逐项对照实际支持的结论分配给对应因素，不用单次失败断言物理装置不能工作。')
    end()
    section_header('12　完整径向剖面与 UDM 对照')
    para('剖面由直线与流体网格多边形的交集提取，先取单元常值、按径向排序，再在共同半径线性插值。没有把离散单元结果称为实验测点。68/75/84/110 mm 用于线圈与热源区；249 mm 接近炬口；460/662/811 mm 用于后腔热核与出口。无对应实测的压力、速度、电导率和力只作模型诊断。')
    P.append(table([dict(slot=0,P='LTE电导率 S/m',EM='电导率 S/m'),dict(slot=5,P='0；未求解线圈电流',EM='峰值线圈电流 A'),dict(slot=7,P='指定原始热源 W/m³',EM='相量焦耳热 W/m³'),dict(slot=8,P='0；未求解径向力',EM='实际径向力源 N/m³'),dict(slot=9,P='0；未求解轴向力',EM='实际轴向力源 N/m³'),dict(slot='12–19',P='无效历史槽清零',EM='Eθ/Jθ/Bx/Br的实虚部分量'),dict(slot=20,P='实际施加热源 W/m³',EM='松弛/限幅后热源 W/m³')],[('slot','UDM槽'),('P','指定源'),('EM','电磁反馈')]))
    group(lambda f,l,k:f.startswith('profiles_'),'对照组的物性、总功率及流动闭合可能不同，图例不是单因素归因结论。相同条件的网格差异请优先读第06节。')
    end()
    section_header('13　复算、文件入口与清理')
    para('推荐通过 v1/START_HERE.html 或 v1/README.md 查找算例、UDF 与报告。交付包内两份 C 源码必须成对使用；Fluent 选择2D双精度、单计算进程，读取 case/data 后在新 ASCII 目录自动重新编译，不初始化、不套用旧 D3/control_state 流程。两个 UDS 输运关闭，至少23个 UDM。物性函数名保留0_1atm仅为兼容，Q 系列实际表压强为10000 Pa。')
    para('本地场、网格、编译 DLL、服务连接文件和令牌不进入 Git。Git 保存报告源、必要图表、精简证据 CSV、哈希、构建与复算脚本和明确的源码目录。二进制交付仅在本地 FINAL。清理仅对经盘点的可重建编译缓存和本轮排版缓存进行，唯一场、父输入、失败证据、v0 与交付原件保留。实际删除清单和释放空间另存 cleanup_manifest.json。')
    para('重要证据：metrics.csv、field_sources.csv、benchmark_points.csv、enthalpy_25mm.csv、mesh_metrics.csv、mesh_profile_differences.csv、checkpoint_profile_differences.csv、numeric_screen.json、em_algebra_audit.json、digitization_metadata.json、profiles.csv。每组运行原件还保留完整 c90.csv、原生收支与源码清单。')
    P.append(table(source_rows,[('case','试验'),('checkpoint','保存场'),('case_sha256','case SHA-256'),('data_sha256','data SHA-256'),('passed_numeric_screen','初筛通过')]))
    end()
    section_header('14　文献、适用范围与后续研究')
    para('[1] Yu M. 等，2014，Plasma Science and Technology 16(10), 930–939，<a href="https://doi.org/10.1088/1009-0630/16/10/06">doi:10.1088/1009-0630/16/10/06</a>。主对标：§2.1热源、§2.3壁温、图12–15。')
    para('[2] Fujita K. 等，2008，Journal of Thermophysics and Heat Transfer，<a href="https://doi.org/10.2514/1.34032">doi:10.2514/1.34032</a>。主实验五点与误差棒取图11，1.8 g/s试次；不得与2.0 g/s工况混用。')
    para('[3] Fujita K. 等，2009，<a href="https://doi.org/10.2514/1.43275">doi:10.2514/1.43275</a>。70/90/110 kW功率趋势与测温/焓定义，绝对站位仍有限制。[4] Fujita K. 等，2004，<a href="https://doi.org/10.2514/6.2004-2681">doi:10.2514/6.2004-2681</a>。早期光谱与分温定义。')
    para('[5] 喻明浩，2019，物理学报68，<a href="https://doi.org/10.7498/aps.68.20190865">doi:10.7498/aps.68.20190865</a>。四温、电磁与湍流条件讨论。第三方文献译文和参数卡仅用于索引，原 PDF 与项目当前源码优先。知识库中把 Yu 2014 描述为电磁/洛伦兹联立的简卡与正文不一致，已在本报告纠正引用。')
    para('本轮验证的对象是稳态热启动离散模型。未验证冷启动、真实时间稳定性、三维入射角/旋流、非LTE、有限速率化学、完整辐射、真实电路或装置级效率。若后续开展 v2，应先选定物理模型和可对应的实验测量，再分别验证 RF 边界与离散、热化学/输运、入口动量结构和后腔出口，而不是仅调整热源强度去拟合温度。v1 的可复算交付和未解决问题都属于本阶段成果。')
    end()
    nav='<nav><b>阅读导航</b>'+''.join(f'<a href="#{a}">{t}</a>' for a,t in toc)+'</nav>'
    title='ICP v1 最终研究报告'+(' · 执行中试稿' if args.draft else '')
    css='''@page{size:A4;margin:15mm 14mm 17mm}*{box-sizing:border-box}body{margin:0;background:#edf2f5;color:#153047;font:15px/1.75 "Microsoft YaHei",sans-serif}main{max-width:1160px;margin:25px auto;background:white;padding:45px 52px}h1{font-size:36px;line-height:1.25;color:#123b50}h2{color:#126782;border-bottom:2px solid #c9dce3;padding-bottom:10px;margin-top:36px}h3{font-size:17px;color:#204b5e}p{text-align:justify}nav{padding:18px;background:#eff6f7;columns:2}nav a{display:block;color:#126782;text-decoration:none;font-size:13px}figure{margin:32px 0;border-top:1px solid #d9e4e8;padding-top:14px;break-inside:avoid}img{display:block;width:100%;height:auto}figcaption{font-size:12px;line-height:1.7;color:#536976}table{border-collapse:collapse;width:100%;font-size:11px;line-height:1.5;margin:20px 0}th{background:#e6f0f4}td,th{padding:7px;border:1px solid #cddde4;overflow-wrap:anywhere}tbody tr:nth-child(even){background:#f6f9fa}.scroll{overflow:auto}.badge{display:inline-block;background:#126782;color:white;padding:4px 14px;font-size:13px}.warn{background:#fff1d7;padding:14px;border-left:5px solid #bc7f20}footer{border-top:1px solid #cddde4;padding-top:20px;font-size:12px}@media print{body{background:white;font-size:10.5pt}main{margin:0;padding:0;max-width:none}h1{font-size:27pt}h2{font-size:17pt;break-after:avoid}h3{font-size:12pt}section{break-before:page}figure{margin:14px 0;break-before:page;break-inside:avoid}figure img{max-height:208mm;object-fit:contain}figcaption{font-size:8.5pt}nav{font-size:9pt}table{font-size:7pt}thead{display:table-header-group}a{color:inherit;text-decoration:none}.scroll{overflow:visible}tr{break-inside:avoid}}'''
    css+='@media print{figure{break-before:auto}figure h3{break-after:avoid}}'
    banner='<p class="warn">执行中试稿：包含尚未完成的计算，仅用于版面和分析流程检查，不能作为最终验收报告。</p>' if args.draft else ''
    actual_figures=sum(1 for p in P if '<figure' in p)
    text='<!doctype html><html lang="zh-CN"><meta charset="utf-8"><title>'+title+'</title><style>'+css+'</style><main><span class="badge">2026-12-21 · 单温空气 · 带后腔体</span><h1>'+title+'</h1><p>Q01 指定热源 / 电磁反馈 / 入口单因素对照 / 网格与文献验证</p>'+banner+f'<p>本版审查 {len(data)} 组保存场，汇集 {actual_figures} 幅图。所有数值、模型差异与异常保留来源。</p>'+nav+''.join(P)+'<footer>报告由本机保存场、项目源码、原始论文与独立积分生成。可点击图像打开原分辨率文件。二进制场不随 Git 仓库分发。</footer></main></html>'
    (OUT/'REPORT.html').write_text(text,encoding='utf8')
    (OUT/'report_manifest.json').write_text(json.dumps(dict(draft=args.draft,cases=len(data),figures=actual_figures,field_sources=source_rows,sections=len(toc)),indent=2,ensure_ascii=False),encoding='utf8')
    print('REPORT BUILT',len(data),'cases',len(figs),'figures',flush=True)
if __name__=='__main__':main()
