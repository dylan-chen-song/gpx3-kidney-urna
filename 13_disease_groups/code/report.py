from pathlib import Path
from base64 import b64encode
import pandas as pd
def pic(name):
 return '<img alt="'+name+'" src="data:image/png;base64,'+b64encode(Path('figures/'+name+'.png').read_bytes()).decode()+'">'
g=pd.read_csv('results/groups.csv')
names={'Control':'对照','GN':'肾小球肾炎合计','LN':'狼疮性肾炎','ANCA':'ANCA 相关肾炎','anti-GBM':'抗 GBM 肾炎','MCD':'微小病变','IgAN':'IgA 肾病','Pyelo':'晚期肾盂肾炎','RCC_like':'肾癌样组织块','Uninvolved_like':'未受累样组织块','DKD':'糖尿病肾病合计'}
def table(st,arms):
 out='<table><tr><th>分组</th><th>n</th><th>总表达量 CPM</th><th>胞外比例</th><th>局部超额 pp</th></tr>'
 for a in arms:
  r=g[(g.study==st)&(g.group==a)].iloc[0]
  out+=f'<tr><td>{names.get(a,a.replace("_"," "))}</td><td>{r.n}</td><td>{r.CPM:,.0f}</td><td>{r.Other_pct:.3f}%</td><td>{r.excess_pp:+.3f}</td></tr>'
 return out+'</table>'
def tests():
 t=pd.read_csv('results/within_slide_exact_tests.csv').query("family=='primary6'")
 out='<table><tr><th>研究</th><th>指标</th><th>同片均差</th><th>双侧 P</th><th>BH q</th></tr>'
 for r in t.itertuples():
  label={'CPM':'总表达量','Other_pct':'胞外比例','excess_pp':'局部超额'}[r.metric]
  v=f'{r.delta_same_slide:+,.0f} CPM' if r.metric=='CPM' else f'{r.delta_same_slide:+.3f} pp'
  out+=f'<tr class="{"hit" if r.BH_q<.05 else ""}"><td>{r.study}</td><td>{label}</td><td>{v}</td><td>{r.P:.5f}</td><td>{r.BH_q:.5f}</td></tr>'
 return out+'</table>'
text=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>GPX3 mRNA 与肾脏疾病</title>
<style>body{{max-width:960px;margin:36px auto;padding:0 4vw 60px;color:#1b3342;font:16px/1.78 -apple-system,BlinkMacSystemFont,"PingFang SC",sans-serif}}h1,h2{{line-height:1.35;letter-spacing:-.03em}}h1{{font-size:34px;margin:.3em 0}}h2{{margin-top:1.65em;font-size:23px}}h3,a,small{{color:#09686c}}small{{font-weight:600;letter-spacing:.08em}}aside{{border-left:4px solid #12817b;padding:14px 21px;background:#edf7f5}}img{{width:100%;display:block;margin:24px auto}}table{{font-size:15px;width:100%;border-collapse:collapse;font-variant-numeric:tabular-nums}}th,td{{text-align:right;padding:8px 10px;border-bottom:1px solid #dce6e8}}td:first-child,th:first-child{{text-align:left}}th{{background:#1b4b58;color:white}}tr:nth-child(odd){{background:#f5f8f9}}tr.hit{{background:#e1f2ec;color:#00605d;font-weight:bold}}p{{margin:.7em 0 1em}}@media print{{body{{font-size:12px}}table,img,aside{{break-inside:avoid}}h2,h3{{break-after:avoid}}}}@media(max-width:600px){{th,td{{padding:5px 2px;font-size:11px}}h1{{font-size:25px}}}}</style>
<small>GPX3　/　人肾空间转录组　/　2026-12-19</small>
<h1>肾脏疾病中 GPX3 mRNA 的丰度与胞外分布</h1>
<aside><b>信号最清楚的是 Hamburg。</b> 同一切片内，肾炎组胞外比例与局部超额分别低 0.385 和 0.384 个百分点，两项 BH q 均为 0.00963。总表达量未检出显著差异。Calgary 的 DKD 组主要表现为总丰度较低，胞外指标在不同病理级别方向不一。四项研究没有显示所有肾病都有相同变化。</aside>
<p>尿液流失假说提出，病变状态下组织内滞留的胞外 GPX3 mRNA 减少，尿中排出增多。Hamburg 的组织侧观察与其中一个预测相符。这里没有配对尿样，也没有测排出速率。疾病与取材方式、组织构成的影响仍可能重叠。</p>
<h2>01　有对照的两项研究</h2>
<p>下表先按人等权描述全体样本。CPM 表示每百万个合格面板生物基因检测点中的 GPX3 数。胞外比例以全部 GPX3 为分母。局部超额反映 GPX3 相对同一 64 μm 空间块其他基因高出多少个百分点（pp）。比较限于同研究。合计行与亚组重叠。</p>
<h3>Hamburg　/　Xenium</h3>{table('Hamburg',['Control','GN','ANCA','LN','anti-GBM'])}
<p>三种肾炎的胞外比例和局部超额均低于对照。狼疮性肾炎组的总丰度均值略高于对照，胞外比例仍较低。三种亚型分开比较时，9 项同片检验均未达到 BH q &lt; 0.05。病变组为活检，对照为肾切除未受累组织，无法从这些数据中分离取材差异。</p>
<h3>Calgary　/　CosMx</h3>{table('Calgary',['Control','DKD','DKD_I','DKD_II','DKD_III','DKD_IV'])}
<p>全体 DKD 的平均 CPM 比对照低 55.3%。I、II 级的两项胞外指标均低于对照，III、IV 级均值回升。IV 级全部位于没有对照的第四张切片，无法将这段变化单独归因于病理分级。这是横断面比较。</p>
<h2>02　同一切片内病例与对照如何变化</h2>
<p>只用病例和对照同时存在的切片，先算各片患者等权的病例均值减对照均值，再对切片等权。Calgary 包含 3 张切片的 9 例 DKD 和 3 例对照，Hamburg 包含 4 张切片的 25 例肾炎和 6 例对照。其余患者保留在上节。两种汇总的样本构成和权重有别。</p>
{tests()}
<p>Calgary 的三张可比切片中三项指标均较低。Hamburg 四张可比切片中有三张胞外比例及局部超额较低，H4 差异最大，H8 略高。H4 有两份对照。样本量小，均值不能描述每一名患者。</p>
{pic('GPX3_within_slides')}
<h2>03　没有独立健康对照的研究</h2>
<h3>Edinburgh　/　CosMx</h3>{table('Edinburgh',['MCD','IgAN','Pyelo'])}
<p>IgA 肾病组三项均值均高于微小病变组。肾盂肾炎来自切除组织，三个诊断组未在同一切片共存，无法分离诊断与切片效应。9 份活检中，控制切片后的秩相关显示，CPM 与 eGFR 负相关（−0.734），与纤维化比例正相关（+0.737），两项 q 均为 0.25。两项胞外指标与两项临床变量的四个关联也均未通过校正。4 份切除标本无数值型 eGFR 或纤维化信息。</p>
<h3>Washington　/　CosMx</h3>{table('Washington',['Uninvolved_like','RCC_like'])}
<p>全部 205 个视野去重后保留。按视野中心间距不超过约 0.85 mm 的邻接关系得到 5 个组织块。依据原论文补图 5 的细胞类型 b、c 分布，1–25 号视野构成的组织块含全部 b、c 细胞中的 21,086 / 22,309（94.5%），据此标记为肾癌样，未使用 GPX3 选区。该标记为推定，缺少逐视野病理金标准。原文肿瘤来自四名供体之一，5 块组织不能当成 5 名独立患者。只有一个肿瘤样块，仅作描述。</p>
{pic('GPX3_groups')}
<h2>04　复算方法与数字核对</h2>
<p><b>冻结范围。</b> 全基因、按基因十折留出、转录本加权 Q10、2 μm 核宽。沿用已保存的逐点标签、切片或数据包级全层计数 P99 门槛和 Rayleigh 拟合结果（KS P &lt; 0.05）。对照基因与目标基因采用同一规则。18 个单位 GPX3 均通过，Other 按项目定义计作胞外 RNA，Unscored 单列。全片重算的 18 个超额值与冻结结果逐一相符。</p>
<p><b>三个终点。</b> 总表达量用全部 GPX3 检测点数和 CPM 表示，原始计数见 samples.csv。CPM 去掉阴性探针等控制项，但包括细胞内外和不可评分的生物检测点。胞外比例为通过筛选的 Other 数除以所有 GPX3 数。对每名样本内每个空间块，以 GPX3 总数乘以其他基因通过筛选的 Other 数对其他全部生物检测点的比例，得到期望数。局部超额为可匹配块观测数减期望数之和，除以该样本全部 GPX3 数，再乘 100。没有参照的块贡献零超额。相对丰度不等于每单位体积的绝对分子数。</p>
<p><b>患者归属。</b> Calgary 用最终 H5AD 的 Treatment_expanded 核实 249 个视野和 17 个 GEO 样本。旧名 DKD_4-3、DKD_4-5 均属 III 级。1A 的 FOV11 及 2A 的 FOV60 按最终对象唯一分配。Edinburgh 使用作者 Specimen_ID 和 GEO 样本病种。Hamburg 依照历史映射，同片原始细胞匹配最近作者细胞，未指派点只在距离最近原始细胞质心 ≤25 μm 时继承样本 ID，保持原分割状态。按作者 Disease 分组，保留全部 63 个样本 ID。8 张有标签切片中，可归属 GPX3 为 7,197,561 / 7,285,787（98.8%），其中 Other 保留 50,462 / 58,997（85.5%）。范围只涵盖可归属信号，远离细胞的点可能丢失。第九片 0011186 无作者标签，仅作整片核对。</p>
<p><b>为何 Calgary 数字有变化。</b> 前次预览按各样本单独筛选背景基因，对照与 DKD 的超额为 17.70 和 15.67 pp。本次为保持和四研究主分析一致，在切片层固定筛选名单，随后按患者汇总，得到 17.19 和 15.03 pp。两次计算的 GPX3 总点数和 Other 点数逐样本相同。</p>
<p><b>探索性统计。</b> 在同片内交换病例标签并固定各组例数，双侧精确 P 按绝对均差不小于实测值的排列比例计算。Calgary、Hamburg 分别枚举 64、43,904 种分组。两研究 × 三指标共 6 项一起做 BH 校正。Hamburg 亚型另做 9 项校正。Edinburgh 的 9 份活检先对变量整体取秩，在片内中心化后求相关，枚举每片内部全部 216 种联合排列，6 项一起校正。不同诊断的取材方式可能导致标签不可交换，结果仅用于关联描述。未把转录本、视野、空间块当作独立患者。</p>
<p><b>资料。</b> <a href="https://doi.org/10.1007/s00011-026-02192-y">Calgary 原文</a> · <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325587">Calgary GEO</a> · <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE294965">Hamburg GEO</a> · <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253439">Edinburgh GEO</a> · <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC12354045/">Washington 原文</a> · <a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278766">Washington GEO</a></p></html>'''
Path('GPX3_disease_CN.html').write_text(text)
