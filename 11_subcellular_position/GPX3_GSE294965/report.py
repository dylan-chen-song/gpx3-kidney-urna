import numpy as np,pandas as pd
from pathlib import Path
S=Path('summary')
def rd(n):return pd.read_csv(S/(n+'.csv'),dtype={'unit':str})
h=rd('GPX3_Hamburg')
s=rd('run_consistency').query("scope==2 and gene=='GPX3'")
v=rd('distance_summary')
u=rd('distance_units')
a=rd('author_summary').query("side=='nonN' and strict==0").set_index('cohort')
auth=rd('author_samples').query("side=='nonN' and strict==0")
sl=h[(h.scope==2)&h.unit.str.isnumeric()].sort_values('unit')
N=len(sl);name='available'+str(N)
def get(k,scope=2):return h[(h.unit==k)&(h.scope==scope)].iloc[0]
z=get(name)
ids=sl.unit.tolist()
def pair(plat='Hamburg',panel='all',strict=0):
 return v[(v.platform==plat)&(v.panel==panel)&(v.scope==2)&(v.strict==strict)].iloc[0]
x=pair();x2=pair(panel='shared246')
f=s[s.endpoint=='log2fc'].iloc[0];g=s[(s.metric=='Peripheral')&(s['mode']==0)].iloc[0]
sh=u.query("platform=='Hamburg' and panel=='shared246' and strict==0 and scope==2")
qc=pd.read_csv('localization/qc.csv',dtype={'unit':str}).query('mode==0')
assert len(qc)==N and qc.unmatched.sum()==0
assert len(sh)==N
assert (sl.unit.isin(sh.unit)).all()
assert x.allEligible_cells==z.Peripheral_cells
raw=pd.read_csv('results/GPX3_slides.csv',dtype={'slide':str})
rr=raw[raw.slide.isin(ids)]
assert rr.qv20_total_n.sum()-rr.qv20_outside_n.sum()==get(name,0).nonN+get(name,0).nuc
sl=sl.merge(sh[['unit','p_nonN']],on='unit')
notes='9 张均已完成，18 个文件的 SHA-256 全部与旧清单相符。' if N==9 else '已完成 8 张。0011287（GSM8933089）分子表未通过完整性检查，本轮未纳入。旧包的 9 张未分配结果不混入本轮。'
t=f'''# GPX3 在肾小管细胞内的位置

GSE294965 · Hamburg Xenium 与三套 CosMx 对照

**GPX3 检测点偏向非核区。在整细胞里能看到它们更靠近分割边界，而只在非核区比较时，差异很小。** 这些结果支持核内外分布对靠边现象有很大贡献。它们不能确定基因是否主动定位到细胞膜，也不能判断管腔侧、基底侧或胞外释放。

## 1　Hamburg 复核

{notes} 逐片重建 480 个生物靶标的 QV≥20 总数及未分配数，全部与原代码包相符。共 {int(rr.qv20_total_n.sum()):,} 个 GPX3 点，其中 {int(rr.qv20_outside_n.sum()):,} 个未分配，细胞内分析仅用其余 {int(get(name,0).nonN+get(name,0).nuc):,} 个原始分配点，未做最近细胞补配。

沿用早期 Calgary 标记组合，LRP2、SLC5A2、SLC5A12 至少检出两种，称为 PT 样。入组不使用 GPX3。Xenium 以 overlaps_nucleus 划分核区与非核区。此处没有作者逐细胞 PT 标签，非核区也不完全等同于 CosMx 的 Cytoplasm。两平台比较沿用原始标签和轮廓，早期 Calgary DAPI 工作使用的像素掩膜与这里的多边形定义有差别。

| 细胞范围 | HiVis 非核 / 核 FC | 同细胞非核超额 | 同细胞 MH OR | SPRAWL Peripheral | 仅保留轮廓内点 |
|---|---:|---:|---:|---:|---:|
'''
for lab,q in [('全细胞',get(name,0)),('≥1 种标记',get(name,1)),('≥2 种标记（主分析）',z),('主分析排除 0011186',get('with_metadata')),('主分析排除整个第 1 批',get('exclude_run1'))]:
 t+=f'| {lab} | {q.FC:.3f} | {q.excess_pp:+.2f} pp | {q.MH_OR:.3f} | {q.Peripheral_score:+.4f} | {q.inside_score:+.4f} |\n'
t+=f'''
- **HiVis 1.1.2** 使用原始 DGE 函数。PT 样细胞里，GPX3 占非核区所有有效点的 {100*z.side1:.3f}%，占核区所有有效点的 {100*z.side2:.3f}%。FC 为含伪计数的组成比，排名 {int(z.display_rank)}/{int(z.eligible)}，展示排名要求合计至少 100 点。不能解读为浓度倍数。
- **同一细胞内** 固定每个细胞的核区点数、非核区点数和 GPX3 总数。保留两个区域都有点且有其他基因的 {int(z.cells):,} 个细胞。{int(z.spots):,} 个 GPX3 中，实际非核 {int(z.obs):,} 个，随机交换标签下预期约 {z.expected:,.0f} 个。MH OR 汇总的是按细胞分层的优势比。
- **SPRAWL 0.5** 沿用前次 C++ 加速实现。对每个细胞内到二维多边形最近线段的距离排名，比较 GPX3 中位排名与该细胞全部点的中间排名。{int(z.Peripheral_cells):,} 个细胞等权，分数为正表示靠边，不能换算为百分点。排名 {int(z.Peripheral_rank)}/{int(z.Peripheral_eligible)}，展示时每个基因至少 100 个合格细胞。原始分配与轮廓部分不一致，全部合格 GPX3 点中有 {100*(1-qc.GPX3_inside.sum()/qc.GPX3_kept.sum()):.2f}% 在其轮廓外，严格筛选结果见上表。其余三个指标已列入全基因文件。
- **重复单位** 共 5 个实验批次，先按批次内切片等权计算方向。FC 和 Peripheral 都是 5/5 批为正，双侧符号检验均为 p={f.run_sign_p:.4f}，分指标全基因 BH q 分别为 {f.run_BH_q:.4f}、{g.run_BH_q:.4f}。5 个批次的双侧检验最小 p 即 0.0625。不能据此声称供体层面显著。分子 Fisher 检验和细胞级检验另列，极小概率可能显示为 0 或缺失。0011186 没有作者患者标签，0011762 与其同批。

## 2　把核区的影响分开

在同一细胞内随机取一个 GPX3 点及一个其他靶标点，比较谁离分割轮廓更近。并列计半，细胞等权。50% 表示没有总体方向偏好。只纳入非核区里两类点均有的细胞，使每行两列比较用同一批细胞。这个概率是补充指标，和 SPRAWL 得分分开报告。CosMx 非核区包含 Cytoplasm 和 Membrane。

| 数据和入组 | 合格细胞 | 全部分配点 | 只比较非核点 |
|---|---:|---:|---:|
'''
for label,row in [('Hamburg · PT 样',x),('Calgary · PT 样',pair('Calgary')),('Hamburg · PT 样 · 共同 246 基因',x2),('Calgary · PT 样 · 共同 246 基因',pair('Calgary','shared246')),('Calgary · 作者 PT',a.loc['C']),('Edinburgh · 作者 PT',a.loc['E']),('Washington · 作者 PT',a.loc['W'])]:
 t+=f'| {label} | {int(row.cells):,} | {100*row.p_all:.2f}% | {100*row.p_nonN:.2f}% |\n'
t+=f'''
Hamburg 在共同面板下，逐张非核区结果范围为 {sh.p_nonN.min()*100:.2f}% 至 {sh.p_nonN.max()*100:.2f}%，严格限于轮廓内后合并为 {100*pair(panel='shared246',strict=1).p_nonN:.2f}%。共同面板改变了对照基因和少量合格细胞，不能把变化全部归因于某个特定基因。Washington 为单个多组织块，沿用此前核验的重复处理。成对比较中两类点均重复两遍，分子和分母同倍增加，已核对去重后的细胞数和 GPX3 数。
 
## 3　如果只保留核内外组成，预期多靠边

这一步纳入所有同时含 GPX3 和其他基因的合格细胞，不再要求两者同时出现在非核区，因此这里的实际值和上一表不同。固定细胞内所有点坐标和 GPX3 的核内、核外计数，分别在两个区内随机交换 GPX3 与其他靶标标签。用精确公式求平均，无需蒙特卡洛抽样。120 个模拟细胞的穷举结果与公式一致。

| 数据 | 细胞数 | 实际靠边概率 | 固定分区后的预期 | 实际减预期 |
|---|---:|---:|---:|---:|
'''
for label,row in [('Hamburg · PT 样',x),('Calgary · PT 样',pair('Calgary')),('Calgary · 作者 PT',a.loc['C']),('Edinburgh · 作者 PT',a.loc['E']),('Washington · 作者 PT',a.loc['W'])]:
 t+=f'| {label} | {int(row.allEligible_cells):,} | {100*row.p_unrestricted:.2f}% | {100*row.p_expected:.2f}% | {row.residual_pp:+.2f} pp |\n'
t+=f'''
Hamburg 的剩余差异为 {x.residual_pp:+.2f} 个百分点。它还可能包含核区内部的相对位置和核内外跨区配对的影响，不能全部解释为非核区内更靠膜。用全细胞看见的靠边信号与核内外分布有很大重叠，两者不宜作为两份独立的机制证据。接近 50% 也不构成统计等效证明。

## 4　逐片检查

| 切片 | 非核 / 核 FC | MH OR | Peripheral | 限轮廓内 | 共同面板非核靠边概率 |
|---|---:|---:|---:|---:|---:|
'''
for q in sl.itertuples():
 t+=f'| {q.unit} | {q.FC:.3f} | {q.MH_OR:.3f} | {q.Peripheral_score:+.4f} | {q.inside_score:+.4f} | {q.p_nonN*100:.2f}% |\n'
t+='''
**研究判断**　目前最清楚的跨平台现象是 GPX3 检测点的非核区相对富集。独立于核区组成的普遍膜周富集缺乏一致支持。现有检验没有使用管腔轴，也没有检验未分配点是否位于真实细胞外。若追问极性，应在同一非核区内比较腔侧和基底侧，在相近的距核、距分割边界条件下复核。
'''
Path('GPX3_GSE294965.md').write_text(t)
