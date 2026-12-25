import pandas as pd,numpy as np
from pathlib import Path
r=Path('results')
a=pd.read_csv(r/'GPX3_all_detail.csv',dtype={'unit':str})
d=a[a.branch=='legacy'].copy()
v=pd.read_csv(r/'GPX3_historical_detail.csv')
d['fixed_rank']=v[v.branch=='legacy'].one_after_pp_rank.values;d['fixed_n']=v[v.branch=='legacy'].panel_size.values
for b in ['seed73','grid2','grid25']:
 d[b]=a[a.branch==b].set_index('cohort').loc[d.cohort,'one_after_pp_rank'].values
keys=dict(cohort='研究',panel_size='全榜基因数',raw_pp_rank='原始局部超额排名',one_before_pp_rank='P99扣减后扩散前排名',one_after_pp_rank='加入扩散筛选后排名',one_after_pp='筛选后局部超额_pp',fixed_rank='原资格榜新排名',fixed_n='原资格榜基因数',gate_after_pp_rank='同区整基因筛选排名',legacy_layer_pp_rank='全层整基因筛选排名',symmetric_pp_rank='双方按基因扣减排名',post_by_outside_rank='剩余占未指派比例排名',post_by_outside_denominator='剩余占未指派比例可排名数',cond_one_after_pp_rank='未指派条件局部超额排名',conditional_denominator='条件比较可排名数',cond_one_after_pp='条件比较_pp',seed73='换分折排名',grid2='等权网格核宽2排名',grid25='等权网格核宽2.5排名')
d[list(keys)].rename(columns=keys).to_csv(r/'GPX3_排名总览.csv',index=False,encoding='utf-8-sig')
b=pd.read_csv(r/'GPX3_by_unit.csv',dtype={'unit':str,'slide':str});z=b[b.branch=='legacy'].copy()
z['G']=z.study.map(dict(Calgary=989,Edinburgh=960,Washington=1000,Hamburg=480))
keys=dict(study='研究',unit='单位',level='汇总层级',G='基因数',total='原始合格点',outside='未指派',O='Other点',B='同区P99',distance_n='拟合距离数',ks='KS统计量',p='名义P值',q_bh='BH校正值',raw_pp_rank='原始局部超额排名',one_before_pp_rank='扩散前排名',one_after_pp_rank='扩散筛选后排名',one_after_pp='筛选后超额_pp',gate_after_pp_rank='同区整基因筛选排名',legacy_layer_pp_rank='全层整基因筛选排名',cond_one_after_pp='未指派条件超额_pp',cond_one_after_pp_rank='未指派条件超额排名')
z[list(keys)].rename(columns=keys).to_csv(r/'GPX3_逐单位.csv',index=False,encoding='utf-8-sig')
print(d[['cohort','fixed_rank','one_after_pp_rank','seed73','grid2','grid25','gate_after_pp_rank','legacy_layer_pp_rank','post_by_outside_rank','cond_one_after_pp']].round(4).to_string(index=False))
