import sys
from pypdf import PdfReader, PdfWriter, PageObject, Transformation
from reportlab.pdfgen import canvas
import io
P='pub_PDF/'
def compose(out, W, H, items):
    page=PageObject.create_blank_page(width=W,height=H)
    buf=io.BytesIO(); c=canvas.Canvas(buf,pagesize=(W,H)); c.setFont('Helvetica-Bold',10)
    for f,lab,x,y,w in items:   # x,y = top-left in points from top-left; w = target width
        src=PdfReader(f if f.startswith('/') else P+f+'.pdf').pages[0]
        sw=float(src.mediabox.width); sh=float(src.mediabox.height); s=w/sw; h=sh*s
        page.merge_transformed_page(src,Transformation().scale(s,s).translate(x,H-y-h))
        c.drawString(x-2,H-y-2,lab)
        print(f,lab,f"h={h:.0f} bottom={y+h:.0f}")
    c.save(); buf.seek(0); page.merge_page(PdfReader(buf).pages[0])
    w=PdfWriter(); w.add_page(page); w.write(out)
L=lambda: None
if sys.argv[1]=='1':
    compose('Fig1_composite.pdf',504,600,[
     ('Fig1a_UMAP_celltypes','A',8,8,290),
     ('Fig1b_UMAP_by_condition','B',302,8,202),
     ('Fig3a_DEG_counts','E',302,124,202),
     ('Fig1c_DotPlot_markers','C',8,222,290),
     ('Fig2_composition_paired','D',8,366,290),
     ('Fig4a_Hallmark_GSEA_dotplot','F',302,276,202)])
if sys.argv[1]=='2':
    compose('Fig2_composite.pdf',504,640,[
     ('Fig3_volcano_Classical_Mono','A',8,8,160),
     ('Fig5a_Mono_TNFA_GSEA_enrichment','B',172,8,160),
     ('Fig5b_Mono_TNFA_leadingedge_heatmap','C',336,8,166),
     ('Fig5d_TNFA_module_score_by_celltype','D',8,186,326),
     ('Fig3_volcano_CD4_memory_T','E',8,360,160),
     ('Fig6c_CD4naive_cholesterol_heatmap','G',336,226,166),
     ('Fig6e_STAT_LDLR_pairedFC_by_celltype','F',172,400,330)])
