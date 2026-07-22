const pptxgen = require("/sessions/sweet-kind-galileo/mnt/outputs/node_modules/pptxgenjs");
const fs = require("fs");
const VIZ = "/sessions/sweet-kind-galileo/mnt/hmpv_research/docs/visualizations/";
const DIMS = JSON.parse(fs.readFileSync("/tmp/imgdims.json"));

const C = {
  dark: "0E2A3B", darkPanel: "12384C", light: "FFFFFF", offwhite: "F4F7F8",
  ink: "1A2E38", muted: "5B6F79", teal: "0E7C7B", tealLt: "17A2A0",
  A2: "3E8FBF", B2: "D7191C", B1: "E8912F", A1: "2C7BB6", line: "D8E0E3",
};
const HEAD="Cambria", BODY="Calibri";
const W=13.3, H=7.5;

let pres = new pptxgen();
pres.defineLayout({ name:"W", width:W, height:H }); pres.layout="W";
pres.author="HMPV Genomic Surveillance"; pres.title="HMPV Genome: G/F/SH Evolution";

const sh = () => ({ type:"outer", color:"000000", blur:7, offset:3, angle:90, opacity:0.16 });

function footer(slide, n, dark){
  slide.addText(`Metapneumovirus hominis · NCBI + re-fetch · ${n}`,
    { x:0.5, y:H-0.34, w:10, h:0.28, fontFace:BODY, fontSize:8,
      color: dark?"7FA6B8":C.muted, align:"left", valign:"middle" });
}

function imgFit(path, maxW, maxH){
  const d=DIMS[path]; const ar=d[0]/d[1];
  let w=maxW, h=w/ar; if(h>maxH){ h=maxH; w=h*ar; }
  return {w,h};
}

// ---- Title slide ----
function titleSlide(){
  const s=pres.addSlide(); s.background={color:C.dark};
  s.addShape(pres.shapes.RECTANGLE,{x:0,y:0,w:W,h:1.9,fill:{color:C.darkPanel}});
  s.addText("GENOMIC SURVEILLANCE   ·   VIRAL EVOLUTION",
    {x:0.9,y:0.75,w:11,h:0.4,fontFace:BODY,fontSize:13,color:C.tealLt,charSpacing:3,bold:true});
  s.addText("The Human Metapneumovirus Genome",
    {x:0.9,y:2.15,w:11.5,h:0.9,fontFace:HEAD,fontSize:40,bold:true,color:"FFFFFF"});
  s.addText("Evolution and the G / F / SH surface genes",
    {x:0.9,y:3.05,w:11.5,h:0.6,fontFace:HEAD,fontSize:23,color:"CFE4EC",italic:true});
  s.addText([
    {text:"Part I  ",options:{bold:true,color:C.tealLt}},
    {text:"Genome organization, genotype dynamics, selection across three decades",options:{color:"D7E6EC"},},
  ],{x:0.95,y:4.05,w:11.4,h:0.4,fontFace:BODY,fontSize:14,breakLine:true});
  s.addText([
    {text:"Part II  ",options:{bold:true,color:C.tealLt}},
    {text:"G attachment-gene duplications, F conservation, SH variability, antigenic mapping",options:{color:"D7E6EC"}},
  ],{x:0.95,y:4.5,w:11.4,h:0.4,fontFace:BODY,fontSize:14});
  s.addText("David Henke, M.P.H.   |   Cohort: complete genomes, NCBI Nucleotide (1982–2025)",
    {x:0.95,y:5.5,w:11.4,h:0.4,fontFace:BODY,fontSize:12.5,color:"9FC0CE"});
}

// ---- Divider ----
function divider(part, title, bullets){
  const s=pres.addSlide(); s.background={color:C.dark};
  s.addText(part,{x:0.9,y:1.5,w:11,h:0.5,fontFace:BODY,fontSize:15,bold:true,color:C.tealLt,charSpacing:3});
  s.addText(title,{x:0.9,y:2.05,w:11.5,h:1.0,fontFace:HEAD,fontSize:32,bold:true,color:"FFFFFF"});
  s.addShape(pres.shapes.LINE,{x:0.95,y:3.15,w:2.2,h:0,line:{color:C.tealLt,width:2.5}});
  const items=bullets.map((b,i)=>({text:b,options:{bullet:{indent:18},color:"D7E6EC",breakLine:true,paraSpaceAfter:10}}));
  s.addText(items,{x:0.95,y:3.5,w:11.2,h:2.8,fontFace:BODY,fontSize:15.5});
}

// ---- Content (cards) ----
function content(kicker,title,cards,note){
  const s=pres.addSlide(); s.background={color:C.light};
  s.addText(kicker,{x:0.6,y:0.42,w:11,h:0.3,fontFace:BODY,fontSize:12,bold:true,color:C.teal,charSpacing:2});
  s.addText(title,{x:0.6,y:0.72,w:12.1,h:0.7,fontFace:HEAD,fontSize:26,bold:true,color:C.ink});
  const n=cards.length; const cols = n<=2?n: (n<=4?2:3);
  const rows=Math.ceil(n/cols);
  const gx=0.35, gy=0.3; const x0=0.6, y0=1.75;
  const cw=(12.1-(cols-1)*gx)/cols; const chAvail=(H-0.7)-y0;
  const ch=(chAvail-(rows-1)*gy)/rows;
  cards.forEach((c,i)=>{
    const r=Math.floor(i/cols), col=i%cols;
    const x=x0+col*(cw+gx), y=y0+r*(ch+gy);
    s.addShape(pres.shapes.ROUNDED_RECTANGLE,{x,y,w:cw,h:ch,rectRadius:0.06,
      fill:{color:C.offwhite},line:{color:C.line,width:1},shadow:sh()});
    if(c.num){ s.addShape(pres.shapes.OVAL,{x:x+0.22,y:y+0.22,w:0.5,h:0.5,fill:{color:C.teal}});
      s.addText(String(c.num),{x:x+0.22,y:y+0.22,w:0.5,h:0.5,align:"center",valign:"middle",fontFace:HEAD,fontSize:16,bold:true,color:"FFFFFF"}); }
    s.addText(c.head,{x:x+(c.num?0.85:0.3),y:y+0.2,w:cw-(c.num?1.05:0.55),h:0.55,fontFace:HEAD,fontSize:14.5,bold:true,color:C.teal,valign:"middle"});
    s.addText(c.body,{x:x+0.3,y:y+(c.num?0.85:0.8),w:cw-0.6,h:ch-(c.num?1.05:1.0),fontFace:BODY,fontSize:12.5,color:C.ink,valign:"top"});
  });
  if(note){ s.addText(note,{x:0.6,y:H-0.5,w:12.1,h:0.35,fontFace:BODY,fontSize:10.5,italic:true,color:C.muted}); }
}

// ---- Figure slide ----
function figure(kicker,title,img,whatShows,takeaway){
  const s=pres.addSlide(); s.background={color:C.light};
  s.addText(kicker,{x:0.6,y:0.4,w:11,h:0.3,fontFace:BODY,fontSize:12,bold:true,color:C.teal,charSpacing:2});
  s.addText(title,{x:0.6,y:0.7,w:12.1,h:0.65,fontFace:HEAD,fontSize:23,bold:true,color:C.ink});
  const hasSide = whatShows && whatShows.length>0;
  const imgMaxW = hasSide? 8.2 : 12.1;
  const imgMaxH = takeaway? 4.55 : 5.15;
  const {w,h}=imgFit(img,imgMaxW,imgMaxH);
  const ix = hasSide? 0.6 : (W-w)/2;
  s.addImage({path:VIZ+img,x:ix,y:1.5,w,h});
  if(hasSide){
    const bx=9.0, bw=3.75;
    s.addText("WHAT IT SHOWS",{x:bx,y:1.55,w:bw,h:0.3,fontFace:BODY,fontSize:11,bold:true,color:C.teal,charSpacing:1.5});
    const items=whatShows.map(b=>({text:b,options:{bullet:{indent:14},color:C.ink,breakLine:true,paraSpaceAfter:7}}));
    s.addText(items,{x:bx,y:1.9,w:bw,h:4.4,fontFace:BODY,fontSize:11.5,valign:"top"});
  }
  if(takeaway){
    s.addShape(pres.shapes.ROUNDED_RECTANGLE,{x:0.6,y:H-0.92,w:12.1,h:0.62,rectRadius:0.06,fill:{color:"E7F2F2"},line:{color:C.tealLt,width:1}});
    s.addText([{text:"Takeaway   ",options:{bold:true,color:C.teal}},{text:takeaway,options:{color:C.ink}}],
      {x:0.85,y:H-0.92,w:11.6,h:0.62,fontFace:BODY,fontSize:12.5,valign:"middle"});
  }
}

// ---- Genome map slide (shapes) ----
function genomeSlide(){
  const s=pres.addSlide(); s.background={color:C.light};
  s.addText("PART I · GENOME",{x:0.6,y:0.4,w:11,h:0.3,fontFace:BODY,fontSize:12,bold:true,color:C.teal,charSpacing:2});
  s.addText("Organization of the ~13.3 kb HMPV genome",{x:0.6,y:0.7,w:12.1,h:0.6,fontFace:HEAD,fontSize:23,bold:true,color:C.ink});
  // gene map to scale (approx lengths nt)
  const genes=[["N",1185],["P",885],["M",765],["F",1620],["M2",726],["SH",540],["G",711],["L",6018]];
  const tot=genes.reduce((a,g)=>a+g[1],0); const x0=0.7, y=1.55, fullW=11.9, barH=0.6;
  let x=x0;
  const gcol={F:C.teal,G:C.B2,M2:"6C5CE7"};
  genes.forEach(([g,l])=>{
    const gw=fullW*l/tot;
    const fill = gcol[g]||"9FB4BD";
    s.addShape(pres.shapes.RECTANGLE,{x,y,w:gw,h:barH,fill:{color:fill},line:{color:"FFFFFF",width:1.2}});
    s.addText(g,{x,y,w:gw,h:barH,align:"center",valign:"middle",fontFace:HEAD,fontSize: gw<0.5?9:12,bold:true,color:"FFFFFF"});
    x+=gw;
  });
  s.addText("3′",{x:x0-0.28,y,w:0.25,h:barH,align:"center",valign:"middle",fontFace:BODY,fontSize:12,bold:true,color:C.muted});
  s.addText("5′",{x:x0+fullW+0.03,y,w:0.25,h:barH,align:"center",valign:"middle",fontFace:BODY,fontSize:12,bold:true,color:C.muted});
  s.addText("Gene order & relative length to scale from the A2 reference (FJ168779). F and G highlighted.",
    {x:0.7,y:y+barH+0.08,w:6.2,h:0.3,fontFace:BODY,fontSize:10.5,italic:true,color:C.muted});
  // M2 split callout (to the right of the caption, clear of cards below)
  const m2x = x0 + fullW*(genes.slice(0,4).reduce((a,g)=>a+g[1],0))/tot;
  const cbx=8.55, cby=y+barH+0.05, cbw=4.15, cbh=1.05;
  s.addShape(pres.shapes.LINE,{x:m2x,y:y+barH,w:cbx-m2x+0.4,h:0,line:{color:"6C5CE7",width:1,dashType:"dash"}});
  s.addShape(pres.shapes.LINE,{x:cbx+0.4,y:y+barH,w:0,h:0.05,line:{color:"6C5CE7",width:1,dashType:"dash"}});
  s.addShape(pres.shapes.ROUNDED_RECTANGLE,{x:cbx,y:cby,w:cbw,h:cbh,rectRadius:0.06,fill:{color:"F0EEFC"},line:{color:"6C5CE7",width:1},shadow:sh()});
  s.addText([
    {text:"M2 = two overlapping ORFs\n",options:{bold:true,color:"4B3FB0",breakLine:true}},
    {text:"M2-1  564 nt / 187 aa (processivity)     ",options:{color:C.ink}},
    {text:"M2-2  216 nt / 71 aa (RNA-switch)\n",options:{color:C.ink,breakLine:true}},
    {text:"frames overlap ~53 nt",options:{italic:true,color:C.muted}},
  ],{x:cbx+0.2,y:cby+0.1,w:cbw-0.4,h:cbh-0.2,fontFace:BODY,fontSize:10.5});
  // three text blocks
  const blocks=[
    ["Internal genes (N, P, M, M2, L)","Replication & packaging machinery; strongly conserved across subgroups and time. L (polymerase) is the largest gene (~6 kb)."],
    ["Surface genes (F, SH, G)","Exposed to the immune system. F mediates fusion and is conserved; SH and especially G are the most variable, carrying the antigenic signal."],
    ["Four co-circulating subgroups","A1, A2, B1, B2 are distinguished genome-wide. A2 — host of the G duplications — dominates the contemporary record."],
  ];
  const cw=3.83, bx=0.7, by=3.9, gap=0.3;
  blocks.forEach((b,i)=>{
    const x=bx+i*(cw+gap);
    s.addShape(pres.shapes.ROUNDED_RECTANGLE,{x,y:by,w:cw,h:2.55,rectRadius:0.06,fill:{color:C.offwhite},line:{color:C.line,width:1},shadow:sh()});
    s.addText(b[0],{x:x+0.28,y:by+0.24,w:cw-0.56,h:0.9,fontFace:HEAD,fontSize:14,bold:true,color:C.teal});
    s.addText(b[1],{x:x+0.28,y:by+1.05,w:cw-0.56,h:1.4,fontFace:BODY,fontSize:12,color:C.ink});
  });
}

// ---- Reference-strain table slide ----
function refTableSlide(){
  const s=pres.addSlide(); s.background={color:C.light};
  s.addText("PART I · REFERENCE STRAINS",{x:0.6,y:0.4,w:11,h:0.3,fontFace:BODY,fontSize:12,bold:true,color:C.teal,charSpacing:2});
  s.addText("The four subgroup reference genomes",{x:0.6,y:0.7,w:12.1,h:0.6,fontFace:HEAD,fontSize:23,bold:true,color:C.ink});
  const hdr = ["Subgroup","Strain","Accession","Collected","Location","Genome","G CDS"];
  const rows=[
    ["A1","00-1 (prototype)","NC_039199","c. 2000*","Netherlands","13,350 nt","711 / 236 aa"],
    ["A2","NL/00/17","FJ168779","02-Apr-2000","Netherlands","13,336 nt","660 / 219 aa"],
    ["B1","NL/1/99","AY525843","c. 1999*","Netherlands","13,293 nt","675 / 224 aa"],
    ["B2","NL/94/01","FJ168778","07-Jan-1994","Netherlands","13,282 nt","711 / 236 aa"],
  ];
  const scol={A1:C.A1,A2:C.A2,B1:C.B1,B2:C.B2};
  const body=[ hdr.map(t=>({text:t,options:{bold:true,color:"FFFFFF",fill:{color:C.dark},fontFace:BODY,fontSize:12.5,align:"center",valign:"middle"}})) ];
  rows.forEach(r=>{
    body.push(r.map((t,ci)=>({text:t,options:{
      fontFace:BODY,fontSize:12.5,color: ci===0?"FFFFFF":C.ink, bold: ci===0,
      fill:{color: ci===0? scol[r[0]] : "FFFFFF"}, align:"center", valign:"middle"}})));
  });
  s.addTable(body,{x:0.6,y:1.7,w:12.1,colW:[1.3,2.2,1.7,1.9,2.1,1.5,1.4],rowH:0.5,
    border:{pt:1,color:C.line}});
  s.addText([
    {text:"Pre-duplication A2 anchor:  ",options:{bold:true,color:C.teal}},
    {text:"NL/00/17 (FJ168779) carries the ancestral 219-aa G with no duplication — the reference for the G indel module.  ",options:{color:C.ink}},
    {text:"All four are Dutch isolates (1994–2000) from the group that first described HMPV — convenient anchors, not a global panel.",options:{color:C.ink}},
  ],{x:0.6,y:4.5,w:12.1,h:1.1,fontFace:BODY,fontSize:13});
  s.addText("* A1 and B1 GenBank records lack an explicit collection_date; dates inferred from strain designation.  Genome length varies <70 nt across subgroups; structural difference concentrates in the G CDS.",
    {x:0.6,y:5.7,w:12.1,h:0.7,fontFace:BODY,fontSize:10.5,italic:true,color:C.muted});
}

// ================= BUILD =================
titleSlide();

content("BACKGROUND","Why surveil the HMPV genome and its G, F & SH genes?",[
  {num:1,head:"A pervasive respiratory pathogen",body:"HMPV (Pneumoviridae; now Metapneumovirus hominis) is a leading cause of acute lower-respiratory infection in infants, older adults, and the immunocompromised, in seasonal winter–spring epidemics."},
  {num:2,head:"A compact non-segmented genome",body:"A ~13.3 kb negative-sense ssRNA genome encodes nine proteins in fixed order (N–P–M–F–M2–SH–G–L). Four subgroups (A1, A2, B1, B2) co-circulate."},
  {num:3,head:"Defining the surface phenotype",body:"The attachment glycoprotein G is the most variable protein and drives antigenic change; the fusion protein F is highly conserved and is the principal neutralizing-antibody and vaccine target."},
  {num:4,head:"Duplications reshape the G antigen",body:"Predominantly in A2, C-terminal G duplications (180-nt and 111-nt) lengthen the protein and add O-glycosylation sites — a candidate glycan-shield immune-evasion mechanism."},
]);

content("OBJECTIVE","Aims of the analysis",[
  {num:1,head:"Acquire & curate",body:"Retrieve all public genomes under the current taxon (Metapneumovirus hominis) and harvest collection date, country, and host per sample."},
  {num:2,head:"Genotype & QC",body:"Classify into A1/A2/B1/B2 by 6-mer composition, rejecting contamination, non-coding garbage, and over-divergent records."},
  {num:3,head:"Characterize & date",body:"Compute codon-aware identity, per-site entropy, and dN/dS per gene; stratify by genotype × fixed 5-year block."},
  {num:4,head:"Resolve G / F / SH indels",body:"Detect and classify G duplications (111-/180-nt) against a pre-duplication reference; verify F is frameshift-free; profile SH variability."},
],"Reproducible, QC-gated pipeline; a fixed query date and accession manifest pin the cohort. A2.2.2 is the most abundant contemporary clade.");

content("METHODS","The pipeline",[
  {num:1,head:"Acquire",body:"E-utilities pull all complete genomes (12–15 kb); collection_date, country and host harvested per sample."},
  {num:2,head:"Genotype & QC",body:"6-mer composition assigns A1/A2/B1/B2; longest-ORF, decoy and divergence tests reject contamination."},
  {num:3,head:"Codon-aware align",body:"MAFFT (deterministic FFT-NS-i) aligns genomes and per-gene amino acids; codons reconciled onto the AA alignment."},
  {num:4,head:"Characterize",body:"Gap-free AA & NT identity, per-site Shannon entropy and pairwise dN/dS computed per gene."},
  {num:5,head:"InDel module",body:"Anchored ORF-walking + pairwise alignment to the pre-duplication reference classifies G/F indels; scores glycosylation & charge."},
  {num:6,head:"Expand — GISAID (planned)",body:"Enrich under-sampled 180-nt / B-lineage sets via a terms-compliant authenticated GISAID export (not scripted access); dedup vs NCBI; carry attributions."},
]);

// PART I
divider("PART I","The HMPV genome and its evolution",[
  "Genome organization: nine genes in a fixed ~13.3 kb order (M2 = two overlapping ORFs).",
  "Genotype composition through three decades of sampling.",
  "Genome conservation and drift; selection by gene.",
]);
genomeSlide();
refTableSlide();

content("PART I · CLASSIFICATION HISTORY","How genotypes have historically been classified",[
  {head:"Original scheme (2002–2004)",body:"After HMPV was described (van den Hoogen 2001), phylogeny split it into two lineages A and B, each into two sublineages — A1, A2, B1, B2 — built on the F and G genes (not G alone)."},
  {head:"G vs F: concordant",body:"Grouping is concordant whether F or G is used; G is the most variable so gives the best discrimination, F is used where a stable target is preferred. So classification has been F/G-concordant, not G-only."},
  {head:"Expansion & standardization",body:"A2 was later subdivided (A2a/A2b, then A2.1/A2.2 duplication clades) via F and N phylogeny. The field now converges on whole-genome phylogeny and the standardized Nextclade hMPV dataset (2025)."},
],"This pipeline uses a heuristic 6-mer + F-identity call, concordant with A/B sublineages; adopting Nextclade would standardize A2.2.1 vs A2.2.2 naming.");

figure("PART I · FIGURE 1","Genotype composition through time","hmpv_temporal_composition.png",
  ["All four subgroups co-circulate; sampling concentrates in 2015–2024.",
   "A2 is the most-sequenced lineage in every recent block.",
   "B2 rises markedly in 2020–2024; B1 a steady minority.",
   "Sparse pre-2005 sampling — read early trends with caution."],
  "Contemporary surveillance is A2-dominated — the lineage in which the Part II duplications arise.");

figure("PART I · FIGURE 2","Genome-wide classification & characterization","hmpv_characterization_summary.png",
  ["A. QC outcomes: A2 dominates, then B2, B1; A1 rare.",
   "B. AA identity ~99% for internal genes & F; drops sharply for SH and G.",
   "C. G shows a discrete multi-modal length distribution; A2 carries longer alleles.",
   "D. Panel D is now a genotype counts + % table (next)."],
  "Variation concentrates in G and SH; internal machinery and F are conserved.");

figure("PART I · FIGURE 2D","Panel D — genotype composition (counts + %)","fig2_panelD_counts_table.png",
  ["Replaces the former dN/dS bar chart with an exact counts/% table.",
   "A2 alone = 57.0% of QC-passing complete genomes.",
   "Same denominator (1,005 complete genomes) as panel A.",
   "B2 27.1%, B1 14.4%, A1 1.5%."],
  "A2 is the majority of the complete-genome cohort — the duplication-bearing lineage.");

figure("PART I · FIGURE 3","Protein conservation over time, per gene","hmpv_temporal_identity_bygene.png",
  ["Re-faceted BY GENE with collection time on the x-axis.",
   "Internal genes & F: near-flat ~95–100% across decades.",
   "G shows a clear downward drift (rising antigenic change).",
   "F stays tightly conserved — a durable target."],
  "Conservation is temporally stable: F is durable; G's identity genuinely declines over time.");

content("PART I · SYNTHESIS","How the HMPV genome is evolving",[
  {head:"A conserved core, a variable surface",body:"Replication genes and F hold ~99% amino-acid identity genome-wide; diversity concentrates in the G and SH surface proteins."},
  {head:"Purifying selection dominates",body:"dN/dS is below 1 for every gene, but highest at G and SH — the loci under the strongest diversifying pressure."},
  {head:"An A2-dominated present",body:"Genotype A2 is the most-sequenced lineage of the contemporary era, with B2 rising since 2020."},
  {head:"Time-resolved and reproducible",body:"Genotype × 5-year stratification, anchored by per-sample collection dates, turns the static record into a measurable temporal trend."},
]);

// PART II
divider("PART II","The attachment (G), fusion (F) & small-hydrophobic (SH) genes",[
  "G — most variable protein: C-terminal duplications and a shifting glycan shield.",
  "F — conserved fusion machinery: frameshift-free, a rational vaccine target.",
  "SH — second-most-variable surface gene, added to the inquiry; contrast to F.",
  "Indels resolved against a pre-duplication reference to avoid misassembly artifacts.",
]);

figure("PART II · FIGURE 4","Chronology of the G duplication across genotypes","G_duplication_by_year.png",
  ["Each subtype analyzed SEPARATELY; indels attributed uniquely per subtype.",
   "A2: 180-nt peaks ~2017, 111-nt dominant from 2019.",
   "180→111 consistent with partial deletion (180−69=111).",
   "Now also in B1 (2015–19) and B2 (2023–25) — independent gains."],
  "The 111-nt allele dominates contemporary A2; duplications emerged independently in B1 and B2.");

figure("PART II · FIGURE 4b","G-indel class by time AND sampling location","G_indel_by_time_and_geography.png",
  ["One panel per top sampling country; stacked by duplication class.",
   "USA contributes ~470 of ~654 duplication-bearing alleles.",
   "111-nt rise is multi-continental (USA, Australia, Japan, Greece).",
   "180-nt stays geographically narrow (USA, AU, NL, ZA)."],
  "Duplication-bearing G concentrates in the most-sequenced countries; 111-nt spreads broadly, 180-nt stays restricted.");

figure("PART II · FIGURE 5","Focused A2 / B2 / B1 comparison","fig5_A2_B2_B1_comparison.png",
  ["Now three subtypes (A2 1,284 · B2 652 · B1 398).",
   "B: G is the lowest-identity gene in every subtype.",
   "C: A2 G length is multi-modal (duplication mode); B1/B2 tighter.",
   "Duplication is overwhelmingly an A2 phenomenon."],
  "Across all three subtypes the duplication is a discrete length shift, concentrated in A2.");

content("PART II · G GENE","The G duplication–deletion model & the glycan shield",[
  {head:"Length model",body:"Ancestral G 219 aa (none) → 111-nt dup 256 aa (+37, dominant 2019→) → 180-nt dup 279 aa (+60, peaks 2017). Both in the C-terminal mucin domain."},
  {head:"A growing glycan shield",body:"Duplications add many Ser/Thr O-glycosylation sites and net positive charge, plausibly masking neutralizing epitopes (immune-evasion hypothesis)."},
  {head:"Duplication then deletion",body:"180-nt preceded 111-nt (180−69=111) — expansion followed by partial deletion, not two independent gains within A2."},
  {head:"Reference choice matters",body:"Indels scored against a PRE-duplication A2 reference; a post-duplication reference silently collapses the signal (documented misassembly)."},
]);

figure("PART II · G LOCATION","Where do the G duplications insert?","G_duplication_insertion_location.png",
  ["Within a subtype: tightly clustered in the C-terminal mucin ectodomain.",
   "A2: 111-nt ~aa 158, 180-nt ~aa 185 (downstream of the TM anchor).",
   "Between subtypes: anchor differs (B1 ~225, B2 ~234).",
   "Supports recurrent, INDEPENDENT gains per subtype."],
  "All duplications land in the mucin ectodomain, but the exact coordinate is subtype-specific.");

figure("PART II · SECRETORY G?","Premature stop codons in G — by subtype & time","G_stop_codons_by_subtype_time.png",
  ["Premature stops are rare & sporadic (A2 2.5%, B1 1.5%, B2 9.9%).",
   "Stops fall in the ectodomain (~aa 150–205); no time trend.",
   "TM anchor (~aa 33–53) sits upstream — it is retained.",
   "So a truncated G stays MEMBRANE-BOUND, not secreted."],
  "Early stops are rare, B2-skewed and downstream of the anchor — not a secretory form; a secreted G would need N-terminal anchor loss (not seen).");

figure("PART II · ANTIGENIC MAP","Antigenic sites & conserved domains, per gene & subtype","antigenic_conserved_domains_by_gene_subtype.png",
  ["Per-residue identity vs subtype reference; B1 re-fetched from NCBI.",
   "G: conserved cyto/TM, highly variable mucin ectodomain (antigenic/glycan zone).",
   "F: near-100% conserved end-to-end — structural basis as a broad immunogen.",
   "SH: variable ectodomain, intermediate between F and G."],
  "F is uniformly conserved; G's mucin ectodomain and SH's C-terminus carry the antigenic variability across A2/B1/B2.");

content("PART II · F GENE","The fusion protein: a stable vaccine anchor",[
  {head:"~99% AA identity",body:"To reference in every 5-year block — no temporal drift, unlike G."},
  {head:"0 frameshifts / 2,370 genomes",body:"No frameshift indels; stable modal F coding length of 1,620 nt."},
  {head:"The rational immunogen",body:"F is the dominant neutralizing-antibody target; stability across subgroups and decades supports broadly protective F-based vaccines and monoclonals."},
  {head:"A built-in negative control",body:"F's stable reading frame validates the indel pipeline: the same method that flags G duplications reports F as frameshift-free."},
]);

content("CAVEATS","Limitations & future directions",[
  {head:"Sampling bias",body:"Public genomes over-represent recent years, A2, and a few countries; 180-nt strains under-sampled in complete genomes. GISAID expansion would help."},
  {head:"Heuristic clade calls",body:"Calls are 6-mer + F-identity heuristics; adopting the Nextclade hMPV dataset would standardize sublineage assignment."},
  {head:"Date dependence",body:"Temporal trends depend on the collection_date qualifier; undated records are retained but excluded from dated trends."},
  {head:"Future directions",body:"Nextclade + phylogenetic dating on a time-resolved tree; map new glycosylation sites onto G structure; correlate duplication class with geography, host & severity."},
]);

// Conclusion
(function(){
  const s=pres.addSlide(); s.background={color:C.dark};
  s.addText("CONCLUSION",{x:0.9,y:1.4,w:11,h:0.4,fontFace:BODY,fontSize:14,bold:true,color:C.tealLt,charSpacing:3});
  s.addText("A conserved genome with a fast-moving surface",{x:0.9,y:1.9,w:11.5,h:1.0,fontFace:HEAD,fontSize:30,bold:true,color:"FFFFFF"});
  s.addShape(pres.shapes.LINE,{x:0.95,y:3.0,w:2.2,h:0,line:{color:C.tealLt,width:2.5}});
  s.addText("Part I shows an HMPV genome held under strong purifying selection, with antigenic change concentrated in the G and SH surface proteins of an A2-dominated population. Part II resolves that change: G is sweeping through successive C-terminal duplications — the 111-nt allele now dominant, landing in the mucin ectodomain at subtype-specific positions, and adding a glycan shield — while F remains conserved and frameshift-free, anchoring vaccine and therapeutic design.",
    {x:0.95,y:3.35,w:11.3,h:2.6,fontFace:BODY,fontSize:16,color:"E6EFF3",lineSpacingMultiple:1.15});
})();

pres.writeFile({fileName:"/sessions/sweet-kind-galileo/mnt/outputs/HMPV_Genome_GF_Evolution_updated.pptx"})
  .then(f=>console.log("WROTE",f));
