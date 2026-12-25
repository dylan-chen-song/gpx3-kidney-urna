from pathlib import Path
import pymupdf as pdf
root=Path(__file__).resolve().parent
ink=(.068,.171,.245); teal=(0,68/255,136/255)
legends=[
("The unassigned fraction of GPX3 exceeded local expectations in all four studies",[
("A, B   Matched views of two regions","Each row shows one Calgary region of interest (ROI). Column A shows the optical image with the original cell outlines. Column B shows the density of other mRNAs in the same region. Open lavender circles mark assigned GPX3 transcripts. Orange dots mark unassigned GPX3 transcripts."),
("ROI 1 and ROI 2","ROI 1 (1A_066, top row) contained 2,188 GPX3 detections, including 527 outside cell masks. ROI 2 (4A_067, bottom row) contained 292 detections, including 114 outside the masks. Scale bars, 50 and 25 µm, respectively. Density excludes GPX3 and control probes. Contours mark 2, 5, 10, 20, 35 and 50 detections per 9 µm²."),
("C, D   Observed and expected fractions","Each row represents a CosMx data package (C) or a Xenium section (D). Calgary contributed four slides, Edinburgh three biopsy packages and one nephrectomy package, Washington one multi-tissue block, and Hamburg nine sections from five runs."),
("Local comparison","Open gold circles show the overall unassigned fraction of other genes. Blue squares show the unassigned fraction of other genes within 64 × 64 µm tiles, weighted by the number of GPX3 detections in each tile. Rose diamonds show the observed GPX3 fraction. The difference is given in percentage points (pp). The platforms use different horizontal scales."),
("E   Cross-platform comparison","We retained 67 genes whose counts exceeded the mean negative-probe count plus two standard deviations in every unit. We averaged the difference between observed and expected fractions across nine equally weighted units per platform. Dashed lines mark zero. GPX3 ranked first on both platforms (CosMx, 13.07 pp and Xenium, 0.973 pp). Blue points identify the four other genes with positive differences in all 18 units.")]),
("Classification of unassigned GPX3 transcripts across four kidney studies",[
("A-C   A single region in Calgary","The same 332 GPX3 detections appear in all three views of field 2A_036, region 06 (DKD_2-1). A shows the brightness-adjusted optical image with original cell outlines. B shows the density of other mRNAs. C shows the maximum cosine similarity between the local expression profile and reference cells. Scale bars, 25 µm."),
("Point classification","Of 101 unassigned detections, 59 scored above the transcript-weighted 10th percentile threshold (0.533) and were classified as cell-like. The other 42 were classified as Other. Gray marks unscorable areas."),
("D-F   Units and denominators","These panels summarize 17 Calgary sample groups, four Edinburgh packages, one Washington block and nine Hamburg sections. For the main enrichment analysis, Calgary samples were grouped into four slides, giving 18 units. That analysis used total counts for the negative-probe filter."),
("D   Negative probes","Within each of the 31 units, unassigned GPX3 counts (rose diamonds) exceeded the 99th percentile (gold marks) of unassigned counts for negative probes (gray dots). The horizontal scale is linear through 10 and logarithmic above 10."),
("E   Diffusion model","For each Other detection, we measured the distance to the nearest centroid of a GPX3-positive cell. Blue curves compare the observed cumulative distribution function (CDF) with the fitted Rayleigh CDF in each unit. The dashed line indicates agreement. All 31 units showed departures from the fitted model."),
("F   Composition of the RNA signal","Rings show the composition of unassigned RNA (uRNA) averaged equally across units within a study. Centers show the unexplained fraction. Bars include all detections in each unit. Numbers to the right give the unassigned fraction. The all-gene group includes GPX3."),
("Classification after filtering","Among scorable unassigned detections at or below the similarity threshold, genes at or below the probe threshold were classified as noise. The distance test separated the remaining genes into diffusion-compatible, unexplained and untested groups."),
("Pooled counts","Across all four studies, 540,387 of 1,251,856 unassigned GPX3 detections (43.17%) remained unexplained after filtering, compared with 8,906,157 of 34,727,174 (25.65%) across all genes.")])]
def make_reading_copy(figs):
    out=root/'figures'; d=pdf.open()
    for idx,(src,(title,entries)) in enumerate(zip(figs,legends),1):
        w=1050;h=w*src[0].rect.height/src[0].rect.width
        p=d.new_page(width=1590,height=h+44)
        p.show_pdf_page(pdf.Rect(16,22,16+w,h+22),src,0)
        p.draw_line((1080,26),(1080,h+16),color=(.77,.84,.87),width=1.1)
        x=1104; right=1560; y=28
        def block(s,sz,bd=False,c=ink,spacing=1.32):
            nonlocal y
            name='hebo' if bd else 'helv';tag=('CaptionBold' if bd else 'CaptionReg')+str(idx)
            p.insert_font(fontname=tag,fontbuffer=pdf.Font(name).buffer)
            line=''
            for word in s.split()+[None]:
                if word is None or pdf.get_text_length((line+' '+word).strip(),fontname=name,fontsize=sz)>right-x-2:
                    p.insert_text((x,y+sz),line,fontname=tag,fontsize=sz,color=c)
                    y+=sz*spacing
                    line=word
                else:line=(line+' '+word).strip()
        block('FIGURE '+str(idx),15.5,True,teal);y+=8
        p.draw_line((x,y),(right,y),color=teal,width=1)
        y+=11;block(title,27 if idx==1 else 23,True,ink,1.19);y+=15
        for head,s in entries:
            block(head,22.3 if idx==1 else 17.1,True,teal);y+=2
            block(s,22.1 if idx==1 else 16.4,False,ink,1.32);y+=20 if idx==1 else 12
        print('Legend lower margin',idx,round(p.rect.height-y,2));assert y<p.rect.height-7
    d.set_toc([[1,'Figure 1. Unassigned GPX3 across studies',1],[1,'Figure 2. Classification of unassigned GPX3',2]])
    d.save(out/'GPX3_Figures_1-2_EN.pdf',garbage=4,deflate=True)
    (out/'Legends_EN.txt').write_text('\n\n'.join('Figure '+str(i)+'. '+t+'\n\n'+'\n\n'.join(h+'. '+s for h,s in a) for i,(t,a) in enumerate(legends,1))+'\n')
    for i,p in enumerate(d,1):p.get_pixmap(matrix=pdf.Matrix(.64,.64)).save(root/'preview'/f'review{i}.png')
