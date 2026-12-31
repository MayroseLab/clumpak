'use strict';
importScripts('mcl-worker-v14.js');
self.onmessage=async ({data})=>{
  try{ self.postMessage(await comparePrograms(data)) }
  catch(e){ self.postMessage({error:e.message||String(e)}) }
};
async function comparePrograms({structure,second,format,format2,labels,popFile,colors,draw,options}){
  validateUploads(structure,second,labels,popFile,draw,colors);
  validateUploads(second);
  configure(options);
  const sets=[{file:structure,type:format,id:1},{file:second,type:format2,id:2}];
  if(format==='admixture'&&format2==='structure')sets.reverse();
  const zip=new JSZip(),modes=[],merged=[],legend=[];
  const progress=progress=>self.postMessage({progress});
  const graphic=draw?readDraw(await checkedText(draw)):null;
  let k,c,firstRows,previous;
  for(const set of sets){
    const {file,type,id}=set;
    progress('Reading '+file.name+'…');
    const data=await prepare(file,true,type,popFile);
    if(data.groups.size!==1)throw Error(file.name+' must contain runs for exactly one K value.');
    const [[size,count,r]]=data.summary;
    if(k!==undefined&&size!==k)throw Error('Both archives must use the same K. Found K='+k+' and K='+size+'.');
    if(c!==undefined&&count!==c)throw Error('Different individual counts ('+c+' and '+count+').');
    k=size;c=count;
    const runs=data.groups.get(k);
    if(!firstRows)firstRows=runs[0].table.trim().split('\n').map(l=>l.split(':')[0].trim());
    if(type==='admixture'&&sets[0].type==='structure'){
      for(const run of runs)run.table=run.table.trim().split('\n').map((l,i)=>firstRows[i]+' : '+l.split(':')[1].trim()+'\n').join('');
    }
    const custom=labels?parseLabels(await checkedText(labels)):data.names?parseLabels(data.names):null;
    if(custom)for(const run of runs)orderedLabels(new Set(run.table.trim().split('\n').map(l=>l.split(/\s+/)[3])),custom,k);
    Object.assign(set,{data,runs,custom,r});
  }
  const {palette,warning}=colors?readColors(await checkedText(colors),k,graphic):{};
  for(const [file,name] of [[labels,'labels.txt'],[popFile,'populations.txt'],[colors,'colors.txt'],[draw,'drawparams.txt']])if(file)zip.file(name,await file.arrayBuffer());
  zip.file('settings.json',JSON.stringify(settings,null,2));
  for(const {file,id,data,runs,custom,r} of sets){
    const tag='Model'+id,root=zip.folder(tag),dir=root.folder('CLUMPP.files');
    progress(tag+' · aligning '+r+' runs for K='+k+'…');
    for(const run of runs)root.file(run.path,await data.zip.file(run.path).async('uint8array'));
    dir.file('ClumppIndFile',runs.map(x=>x.table).join(''));
    dir.file('FilesToIndex',runs.map((x,i)=>i+'\t'+x.name).join('\n'));
    dir.file('clumpp.paramfile',parameters(effectiveRepeats(k,c,r)));
    const pairs=await align(dir,k,c,r);
    dir.file('ClumppPairMatrix',pairs);
    progress(tag+' · detecting modes…');
    const groups=r===1?[[tag,'None','Major','1/1',0,'0']]:await processMatrix(pairs,tag,root.folder('MCL.files'));
    root.file('summary.tsv',['Model\tCutoff\tMode\tRuns\tMean similarity\tRun indices',...groups.map(row=>row.join('\t'))].join('\n'));
    const metadata=[],audit=[],report=[];
    previous=await compareModes(root,data.zip,k,runs,groups,previous,audit,report,custom,metadata,merged);
    root.file('alignment.tsv',audit.join('\n'));
    root.file('detectedModesSummery.log',report.join('\n'));
    for(const m of metadata){
      const mode=metadata.length===2&&m.name==='MinorCluster1'?'MinorCluster':m.name;
      const name=file.name+' | '+mode+' | '+m.fraction+' runs';
      modes.push({k,name,path:tag+'/'+m.name,tag});
      legend.push((legend.length+1)+' - '+tag+' | '+name);
    }
  }
  progress('Computing similarity between all retained modes…');
  const dir=zip.folder('Merged.Modes.CLUMPP.files');
  dir.file('ClumppIndFile',merged.join(''));
  dir.file('clumpp.paramfile',parameters(effectiveRepeats(k,c,merged.length)));
  const pairs=await align(dir,k,c,merged.length);
  dir.file('ClumppPairMatrix',pairs);
  const rows=pairs.trim().split(/\r?\n/).map(l=>l.trim().split(/\s+/));
  if(rows.length!==merged.length||rows.some(row=>row.length!==merged.length))throw Error('Unexpected CLUMPP matrix dimensions.');
  const matrix=['\t'+legend.map((_,i)=>i+1).join('\t'),...rows.map((r,i)=>[i+1,...r].join('\t')),'',...legend].join('\n')+'\n';
  zip.file('Comparison.Of.Models.txt',matrix);
  const ordered=modes.map((m,i)=>({...m,index:i+1,minor:m.path.includes('/MinorCluster')})).sort((a,b)=>Number(a.minor)-Number(b.minor));
  const figures=await drawComparison(zip,ordered,graphic,palette,rows,legend);
  const pdf=zip.file('figures.pdf');
  progress('Creating results ZIP…');
  return {figures,matrix,rows,legend,warning,pdf:pdf?new Blob([await pdf.async('uint8array')],{type:'application/pdf'}):null,blob:await zip.generateAsync({type:'blob',compression:'DEFLATE'})};
}
async function compareModes(root,zip,k,runs,modes,previous,audit,report,custom,metadata,merged){
  let major,minor=0;
  report.push('K='+k);
  for(const [, ,kind,fraction,mean,ids] of modes){
    if(kind==='Filtered')continue;
    const name=kind==='Major'?'MajorCluster':'MinorCluster'+(++minor);
    self.postMessage({progress:'K='+k+' · aligning '+name+' ('+fraction+' runs)…'});
    const selected=ids.split(' ').map(i=>runs[Number(i)]);
    const folder=root.folder(name),dir=folder.folder('CLUMPP.files');
    folder.file('clusterFiles',selected.map(run=>run.name+'\n').join(''));
    dir.file('FilesToIndex',selected.map((run,i)=>i+'\t'+run.name+'\n').join(''));
    dir.file('ClumppIndFile',selected.map(run=>run.table).join(''));
    const texts=await Promise.all(selected.map(run=>zip.file(run.path).async('string')));
    const pop=populationTable(texts[0],selected[0]);
    const populations=pop.trim().split(/\r?\n/).filter(s=>s.trim()).map(s=>s.split(':')[0].trim());
    dir.file('ClumppPopFile',pop);
    const entries=orderedLabels(new Set(populations),custom,k);
    const labels=entries.map(([id])=>id);
    folder.file('labelsBelowFigure',entries.map(([id,name])=>id+' '+name+'\n').join(''));
    const ln=texts.map(s=>s.match(/Estimated Ln Prob of Data\s*=\s*([-+.\deE]+)/)?.[1]);
    const avg=ln.every(Boolean)?(ln.reduce((sum,x)=>sum+Number(x),0)/ln.length).toFixed(3):'NA';
    metadata.push({k:Number(k),name,fraction,similarity:Number(mean).toFixed(3),lnProb:avg==='NA'?'N/A':avg});
    report.push(fraction+'\t\t\t\tLnProb mean: '+avg+'\t\t\t\tMean similarity score: '+Number(mean).toFixed(3));
    if(k!==1)dir.file('clumpp.paramfile',parameters(effectiveRepeats(k,selected[0].count,selected.length)));
    await align(dir,k,selected[0].count,selected.length);
    const path='ClumppIndFile.output';
    const rows=(await dir.file(path).async('string')).trim().split(/\r?\n/).map(line=>{
      const [prefix,values]=line.trim().split(':');
      return {prefix,pop:prefix.split(/\s+/)[3],q:values.trim().split(/\s+/)};
    });
    merged.push((await dir.file(path).async('string')).trim()+'\n');
    const ref=major||previous;
    const order=columnOrder(rows,k,labels,ref);
    const aligned=rows.map(row=>order.map(j=>row.q[j]));
    dir.file(path,rows.map((row,i)=>row.prefix+' : '+aligned[i].join(' ')+'\n').join(''));
    if(kind==='Major')major={k,values:aligned.map(row=>row.map(Number))};
    audit.push([k,name,ref?'K='+ref.k+' major':'First population',ref?(k>8?'Greedy':'Exhaustive'):'Descending mean',order.map(j=>j+1).join(' ')].join('\t'));
  }
  return major;
}

async function drawComparison(zip,audit,graphic,colors,rows,legend){
  async function load(path){
    const r=await fetch(path);
    if(!r.ok)throw Error('Could not load '+path);
    return path.endsWith('.wasm')?new Uint8Array(await r.arrayBuffer()):r.text();
  }
  const [wasmBinary,template,perm]=await Promise.all(['wasm/distruct.wasm','distruct/drawparams','distruct/ClustersPermutationsAndColorsFile'].map(load));
  const pages=[],figures=[];
  for(const {k,name,path,tag,index,minor} of audit){
    const group='K='+k,dir=zip.folder(path),title="#"+index+"  K="+k;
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
      pages.push({plot,title,name,minor});
      figures.push({title:title+' | '+name,svg});
    }catch(e){
      const error=String(e.message||e);
      figures.push({title:title+' | '+name,error});
      dir.file('figure-error.txt',error);
    }
  }
  if(pages.length)zip.file('figures.pdf',summaryPDF(pages,rows,legend));
  return figures;
}


// Stack vector plots at a common scale. Extend the page for larger K ranges.
function summaryPDF(pages,rows,legend){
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
  const keys=legend.flatMap(line=>line.replace(/[^ -~]/g,'?').match(/.{1,94}/g)||[]);
  const width=Math.max(540,rows.length*38+70,...panels.map(p=>p.W))+48;
  const height=200+13*rows.length+11*keys.length+panels.reduce((sum,p)=>sum+p.H+25+11*(p.lines.length-1),0);
  const scale=Math.min(1,14400/height,14400/width);
  const ops=['q '+scale+' 0 0 '+scale+' 0 0 cm',
    'BT /F 17 Tf 36 '+(height-35)+" Td (CLUMPAK - Compare Different Programs) Tj ET"];
  let y=height-56;
  let section;
  for(const [i,p] of panels.entries()){
    if(section!==pages[i].minor){
      section=pages[i].minor;
      y-=12;
      ops.push('BT /F 12 Tf 36 '+y+' Td ('+(section?'Minor':'Major')+' modes for the uploaded data) Tj ET');
      y-=10;
    }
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
  y-=18;
  ops.push('BT /F 12 Tf 36 '+y+' Td (Merged modes pair matrix) Tj ET');
  for(const [i,row] of [rows.map((_,j)=>j+1),...rows].entries()){
    y-=13;
    [i||'',...row].forEach((value,j)=>ops.push('BT /F 8 Tf '+(36+j*38)+' '+y+' Td ('+literal(String(value))+') Tj ET'));
  }
  y-=6;
  for(const key of keys){
    y-=11;
    ops.push('BT /F 8 Tf 36 '+y+' Td ('+literal(key)+') Tj ET');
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
