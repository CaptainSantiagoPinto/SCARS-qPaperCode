#!/usr/bin/env python3
"""Generate the gate-20-dB / Bloch-Messiah-40-dB Raman plots from saved heatmap candidates.

Run: python plot_matched_20dB.py
Requires reportlab. Produces four pages in a PDF used by \includegraphics[page=...].
The BM series reproduces the saved six-gate states exactly,\nnot independent BM optima or a proof of global optimality.
"""
from pathlib import Path
import csv
from math import log10
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
DATA=HERE/"matched_gate20_BM40_2026_10_23.csv"
OUTPUT=ROOT/"figures/SCARS_optimum/elementary_raman_gate20_BM40_python_plots.pdf"
ROWS=sorted(csv.DictReader(DATA.open(newline="")),key=lambda r:int(r["N_total"]))
N=[int(r["N_total"]) for r in ROWS]
C={k:HexColor(v) for k,v in dict(blue="#176b9b",orange="#d78228",
 green="#51865d",purple="#845c9d",gray="#626d75",grid="#e2e7ea").items()}
c=canvas.Canvas(str(OUTPUT),pagesize=(720,440),pageCompression=0,invariant=1)
X0,X1,Y0,Y1=78,690,76,323

def label(x,y,s,size=9,col="gray"):
    c.setFillColor(C.get(col,HexColor("#263844")))
    c.setFont("Helvetica",size)
    c.drawString(x,y,s)

def make(title,ylabel,series,legend,ymin,ymax,ticks,log=False):
    x=lambda n:X0+(log10(n)-1)/4*(X1-X0)
    y=lambda v:Y0+( (log10(v)-log10(ymin))/(log10(ymax)-log10(ymin))
                      if log else (v-ymin)/(ymax-ymin))*(Y1-Y0)
    c.setFillColor(HexColor("#ffffff"));c.rect(0,0,720,440,fill=1,stroke=0)
    label(225,398,title,15)
    c.setLineWidth(.5);c.setStrokeColor(C["grid"])
    for n in N:
        xx=x(n);c.line(xx,Y0,xx,Y1);label(xx-12,56,"10^"+str(round(log10(n))))
    for z in ticks:
        yy=y(z);c.line(X0,yy,X1,yy)
        label(26,yy-3,("10^"+str(round(log10(z))) if log else ("%.1f"%z)))
    c.setStrokeColor(HexColor("#263844"));c.line(X0,Y0,X1,Y0);c.line(X0,Y0,X0,Y1)
    label(281,26,"Total incident photons N_total",11)
    c.saveState();c.translate(21,145);c.rotate(90);label(0,0,ylabel,10);c.restoreState()
    for data,color,style in series:
        points=[(x(n),y(value)) for n,value in data]
        c.setStrokeColor(C[color]);c.setLineWidth(2)
        c.setDash(6,4) if style=="dashed" else c.setDash()
        p=c.beginPath();p.moveTo(*points[0])
        for item in points[1:]:p.lineTo(*item)
        c.drawPath(p,stroke=1);c.setDash()
        for xx,yy in points:
            c.setFillColor(HexColor("#ffffff"));c.circle(xx,yy,3.5,fill=1,stroke=1)
    for i,(color,text) in enumerate(legend):
        yy=371-i*15;c.setStrokeColor(C[color]);c.setLineWidth(2)
        c.line(92,yy,116,yy);label(124,yy-3,text)
    c.showPage()

points=lambda name:[(int(r["N_total"]),float(r[name])) for r in ROWS]
coherent=[(n,1.) for n in N]
make("20 dB gates / BM 40 dB: Raman SNR",
     "Enhancement relative to coherent SCARS",
     [(coherent,"green","dashed"),(points("six_eta"),"blue","solid"),
      (points("BM_eta_equivalent"),"orange","dashed")],
     [("blue","Six-squeezer circuit"),("orange","BM: exact six-gate representation"),
      ("green","Optimized coherent reference")],
     .8,3.5,[1,1.5,2,2.5,3,3.5])
make("Six-squeezer gates: 20 dB per gate",
     "Elementary squeezing gate strength (dB)",
     [(points(k),col,"solid") for k,col in
      [("R_p_dB","blue"),("R_S_dB","orange"),
       ("R_pS_dB","green"),("R_aS_dB","purple")]],
     [("blue","Pump SMS"),("orange","Stokes SMS"),("green","Pump-Stokes TMS"),
      ("purple","Anti-Stokes SMS")],0,20.5,[0,5,10,15,20])
r3={int(q["N_total"]):float(q["R3_eta"])
    for q in csv.DictReader((HERE/"antiStokes_only_20dB_reference.csv").open(newline=""))}
make("Incremental six-gate benefit","Six-gate / anti-Stokes-only SNR",
     [(coherent,"gray","dashed"),
      ([(int(r["N_total"]),float(r["six_eta"])/r3[int(r["N_total"])])
        for r in ROWS],"blue","solid")],
     [("blue","Six-gate / sampled anti-Stokes-only"),("gray","Equal SNR")],
     .85,3.5,[1,1.5,2,2.5,3,3.5])
make("Absolute per-shot elementary Raman SNR","Single-shot output-number SNR",
     [(points("coherent_SNR"),"green","solid"),(points("six_SNR"),"blue","solid"),
      (points("BM_SNR_equivalent"),"orange","dashed")],
     [("blue","Six-squeezer"),("orange","BM: exact six-gate representation"),
      ("green","Optimized coherent SCARS")],
     1e-11,1e-4,[10.**j for j in range(-11,-3)],log=True)
c.save()
print("Wrote",OUTPUT)
