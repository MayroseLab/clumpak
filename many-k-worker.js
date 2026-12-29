'use strict';
importScripts('zip.js','pipeline-v13.1.js','modes-v14.js','figures-v12.js','wasm/distruct.js');
self.onmessage=async ({data})=>{
  try{self.postMessage(await many(data))}
  catch(e){self.postMessage({error:e.message||String(e)})}
};
async function many({structure:file,labels:labelFile,format,popFile,draw,colors}){
  validateUploads(file,labelFile,popFile,draw,colors);

  if(draw && draw.size>1048576)throw Error('Choose a plain text drawparams file under 1 MB.');
  const graphic=draw?readDraw(await checkedText(draw)):null;
  if(!['structure','admixture'].includes(format))throw Error('Select STRUCTURE or ADMIXTURE.');

  self.postMessage({progress:format==='admixture'?'Reading Q matrices…':'Reading STRUCTURE runs…'});
  const {zip,summary:inputs,groups,names}=await prepare(file,true,format,popFile);
  const custom=names?parseLabels(names):format!=='admixture' && labelFile?parseLabels(await checkedText(labelFile)):null;
  if(colors && colors.size>1048576)throw Error('Choose a colors text file under 1 MB.');
  const {palette,warning:colorWarning}=colors?readColors(await checkedText(colors),Math.max(...groups.keys()),graphic):{};
  if(colors)zip.file('colors-upload.txt',await colors.arrayBuffer());
  if(palette)zip.file('colors_file.txt.Sorted',palette);
  if(colorWarning)zip.file('colors-warning.txt',colorWarning);

  if(draw)zip.file('drawparams-upload.txt',await draw.arrayBuffer());
  if(custom)zip.file('population-labels.txt',custom.map(pair=>pair.join(' ')).join('\n')+'\n');
  for(const [k,c,r] of inputs){
    if(r!==1)throw Error('K='+k+' has '+r+' runs. Include one run per K or use the Main Pipeline for replicates.');
    if(k>40)throw Error('DISTRUCT supports up to 40 clusters.');
  }
  const audit=[],table=['K\tFile\tReference\tColumn order (1-based)'];
  let previous;
  for(const [k] of inputs){
    const run=groups.get(k)[0],name=run.name.replace(/\.converted$/,'');
    const group='K='+k;
    self.postMessage({progress:previous?'Aligning '+group+' to K='+previous.k+'…':'Ordering '+group+' by the first population…'});
    const rows=run.table.trim().split('\n').map(line=>{
      const [prefix,q]=line.split(':');
      return {prefix:prefix.trim(),pop:prefix.trim().split(/\s+/)[3],q:q.trim().split(/\s+/)};
    });
    const labels=orderedLabels(new Set(rows.map(row=>row.pop)),custom,k);
    const order=columnOrder(rows,k,labels.map(pair=>pair[0]),previous);
    const values=rows.map(row=>order.map(j=>row.q[j]));
    const dir=zip.folder(group);
    dir.remove('CLUMPP.files');
    dir.file('labelsBelowFigure',labels.map(pair=>pair.join(' ')).join('\n')+'\n');
    dir.file('CLUMPP.files/ClumppIndFile.output',rows.map((row,i)=>row.prefix+' : '+values[i].join(' ')+'\n').join(''));
    const stats=new Map();
    rows.forEach(({pop},i)=>{
      if(!stats.has(pop))stats.set(pop,{n:0,sums:Array(k).fill(0)});
      const item=stats.get(pop);
      item.n++;
      values[i].forEach((v,j)=>item.sums[j]+=Number(v));
    });
    dir.file('CLUMPP.files/ClumppPopFile',Array.from(stats,([id,{n,sums}])=>id+': '+sums.map(x=>(x/n).toFixed(6)).join(' ')+' '+n+'\n').join(''));
    table.push([k,name,previous?'K='+previous.k:'First population',order.map(j=>j+1).join(' ')].join('\t'));
    previous={k,values:values.map(row=>row.map(Number))};
    audit.push({k,name});
  }
  zip.file('alignment.tsv',table.join('\n')+'\n');
  const figures=await drawMany(zip,audit,graphic,palette);
  if(figures.every(f=>f.error))throw Error(figures[0].error);
  self.postMessage({progress:'Creating results ZIP…'});
  const pdf=await zip.file('figures.pdf').async('uint8array');
  return {figures,pdf:new Blob([pdf],{type:'application/pdf'}),warning:colorWarning,blob:await zip.generateAsync({type:'blob',compression:'DEFLATE'})};
}
async function drawMany(zip,audit,graphic,colors){
  async function load(path){
    const r=await fetch(path);
    if(!r.ok)throw Error('Could not load '+path);
    return path.endsWith('.wasm')?new Uint8Array(await r.arrayBuffer()):r.text();
  }
  const [wasmBinary,template,perm]=await Promise.all(['wasm/distruct.wasm','distruct/drawparams','distruct/ClustersPermutationsAndColorsFile'].map(load));
  const pages=[],figures=[];
  for(const {k,name} of audit){
    const group='K='+k,dir=zip.folder(group),title=group;
    self.postMessage({progress:'Drawing '+group+' '+name+'…'});
    try{
      const get=path=>dir.file(path).async('string');
      const [pop,ind,labels]=await Promise.all(['CLUMPP.files/ClumppPopFile','CLUMPP.files/ClumppIndFile.output','labelsBelowFigure'].map(get));
      const n=ind.trim().split('\n').length,m=pop.trim().split('\n').length;
      if(k>40||n>5000||m>5000)throw Error('Plot exceeds the 40-color palette or 5,000 individual/population limit.');
      const drawparams=graphic?effectiveDraw(template,graphic,k,m,n):template.replace(/^#define INDIVWIDTH.*$/m,'#define INDIVWIDTH '+Number((468/n).toPrecision(15))+'\t// (d) width of an individual')
        .replace(/^#define PRINT_LABEL_ATOP.*$/m,'#define PRINT_LABEL_ATOP  0  // (B) print labels above figure');
      const style=graphic?Object.fromEntries([...drawparams.matchAll(/^#define[ \t]+(\w+)[ \t]+(\S+)/gm)].map(m=>[m[1],Number(m[2])])):null;
      dir.file('drawparams',drawparams);
      if(style && style.PRINT_INDIVS===0 && pop.trim().split('\n').some(row=>!row.split(':')[1].trim().split(/\s+/).slice(0,+k).some(Number)))
        throw Error('PRINT_INDIVS 0 needs population Q values in the STRUCTURE input. Use PRINT_INDIVS 1 for simple matrices.');
      const palette=colors || (style?.GRAYSCALE?Array.from({length:+k},(_,i)=>(i+1)+' '+((i+1)/(+k+1)).toFixed(5)).join('\n')+'\n':perm);
      if(style?.GRAYSCALE)dir.file('grayscale.perm',palette);
      const logs=[];
      const mod=await create_distruct({noInitialRun:true,wasmBinary,thisProgram:'distruct',print:s=>logs.push(s),printErr:s=>logs.push(s)});
      const names=new Map(labels.trim().split('\n').map(line=>{
        const i=line.indexOf(' ');
        return [line.slice(0,i),line.slice(i+1)];
      }));
      const numeric=[...names.keys()].map(id=>id+' '+id+'\n').join('');
      for(const [path,data] of Object.entries({pop,ind,labels:numeric,perm:palette,drawparams}))mod.FS.writeFile(path,data);
      const rc=mod.callMain(['-K',String(k),'-M',String(m),'-N',String(n),'-p','pop','-i','ind','-o','out.ps','-b','labels','-c','perm','-d','drawparams']);
      if(rc)throw Error(logs.slice(-6).join(' ')||'DISTRUCT failed');
      let ps=mod.FS.readFile('out.ps',{encoding:'utf8'});
      const plot=drawing(ps,n,style);
      plot.labels=plot.labels.map(([x,id])=>[x,names.get(id)??id]);
      ps=ps.replace(/^(c0 \d+ \d+ bbm \()([-+\d.]+)(\) rotshow)/gm,
        (_,start,id,end)=>start+literal(names.get(id)??id)+end);
      if([...names.values()].some(s=>/[^\d.+-]/.test(s)))
        ps=ps.replace('/Helvetica-Bold findfont fh scalefont setfont','/Helvetica-Bold findfont dup length dict begin {1 index /FID ne {def} {pop pop} ifelse} forall /Encoding ISOLatin1Encoding def currentdict end /LatinBold exch definefont fh scalefont setfont');
      dir.file('distructOutput.ps',ps);
      const svg=style?customPlot(plot,'',true):svgPlot(plot);
      dir.file('distructOutput.svg',svg);
      dir.file('distructOutput.pdf',pdfPlot([{plot}]));
      pages.push({plot,title,name});
      figures.push({title:title+' | '+name,svg});
    }catch(e){
      const error=String(e.message||e);
      figures.push({title:title+' | '+name,error});
      dir.file('figure-error.txt',error);
    }
  }
  if(pages.length)zip.file('figures.pdf',summaryPDF(pages));
  return figures;
}


// Stack vector plots at a common scale. Extend the page for larger K ranges.
function summaryPDF(pages){
  const obj=['','<< /Type /Catalog /Pages 2 0 R >>','','<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>'];
  const refs=['4 0 R'];
  const panels=pages.map(({plot,title,name})=>{
    const label=name.replace(/[^ -~\xA0-\xFF]/g,'?');
    const lines=label.match(/.{1,82}/g)||[''];
    if(plot.style)return {...customPlot(plot),title,lines};
    const [left,down]=margins(plot.labels);
    const ops=['q 1 0 0 1 '+(36+left)+' '+(38+down)+' cm','3 w 0 0 468 50 re S'];
    for(const [x,y,w,h,color] of plot.bars)ops.push(color.join(' ')+' rg '+[x,y,w,h].map(fmt).join(' ')+' re f');
    ops.push('0 g 0.3 w');
    for(const x of plot.separators)ops.push(fmt(x)+' 0 m '+fmt(x)+' 50 l S');
    for(const [x,id] of plot.labels){
      const len=textWidth(id);
      ops.push('BT /F 6 Tf .5 .8660254 -.8660254 .5 '+fmt(x-len*.5)+' '+fmt(-7-len*.8660254)+' Tm ('+literal(id)+') Tj ET');
    }

    return {W:540+left,H:98+down,body:ops.join('\n')+'\nQ\n',title,lines};
  });
  const width=Math.max(540,...panels.map(p=>p.W))+48;
  const height=80+panels.reduce((sum,p)=>sum+p.H+25+11*(p.lines.length-1),0);
  const scale=Math.min(1,14400/height,14400/width);
  const ops=['q '+scale+' 0 0 '+scale+' 0 0 cm',
    'BT /F 17 Tf 36 '+(height-35)+" Td (CLUMPAK - Distruct for many K's) Tj ET"];
  let y=height-56;
  for(const p of panels){
    ops.push('0.7 G 0.5 w 36 '+y+' m '+(width-36)+' '+y+' l S 0 G');
    y-=17;
    ops.push('BT /F 11 Tf 36 '+y+' Td ('+p.title+') Tj ET');
    for(const line of p.lines){
      ops.push('BT /F 8 Tf 88 '+y+' Td ('+literal(line)+') Tj ET');
      y-=11;
    }
    y+=3-p.H;
    ops.push('q 1 0 0 1 '+fmt((width-p.W)/2)+' '+fmt(y)+' cm',p.body,'Q');
  }
  const body=ops.join('\n')+'\nQ\n';
  obj.push('<< /Type /Page /Parent 2 0 R /MediaBox [0 0 '+fmt(width*scale)+' '+fmt(height*scale)+'] /Resources << /Font << /F 3 0 R >> >> /Contents 5 0 R >>',
    '<< /Length '+body.length+' >>\nstream\n'+body+'endstream');
  obj[2]='<< /Type /Pages /Count '+refs.length+' /Kids ['+refs.join(' ')+'] >>';
  let pdf='%PDF-1.4\n',xref='xref\n0 '+obj.length+'\n0000000000 65535 f \n';
  for(let i=1;i<obj.length;i++){
    xref+=String(pdf.length).padStart(10,'0')+' 00000 n \n';
    pdf+=i+' 0 obj\n'+obj[i]+'\nendobj\n';
  }
  return pdf+xref+'trailer\n<< /Size '+obj.length+' /Root 1 0 R >>\nstartxref\n'+pdf.length+'\n%%EOF\n';
}
