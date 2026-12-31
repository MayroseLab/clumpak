'use strict';
importScripts('zip.js','pipeline-v13.1.js');
function estimate(groups,min){
  const keys=[...groups.keys()].sort((a,b)=>a-b);
  if(keys.length<min)throw Error('Include at least '+min+' consecutive K values.');
  const rows=keys.map((k,i)=>{
    if(i&&keys[i-1]+1!==k)throw Error('Missing K='+(keys[i-1]+1)+'. K values must be consecutive.');
    const a=groups.get(k),n=a.length;
    if(n!==groups.get(keys[0]).length)throw Error('K='+k+' has '+n+' runs. Expected '+groups.get(keys[0]).length+'.');
    if(n<2)throw Error('Include at least two runs per K.');
    const mean=a.reduce((s,x)=>s+x,0)/n;
    const sd=Math.sqrt(a.reduce((s,x)=>s+(x-mean)**2,0)/(n-1));
    const sorted=[...a].sort((a,b)=>a-b);
    if(!sd||sorted[0]===sorted[n-1])throw Error('K='+k+' has zero standard deviation. Check the replicate log probabilities.');
    const median=(sorted[Math.floor((n-1)/2)]+sorted[Math.floor(n/2)])/2;
    if(![mean,sd,median].every(Number.isFinite))throw Error('Values outside the supported numeric range at K='+k+'.');
    return {k,n,mean,sd,median};
  });
  const max=rows.reduce((m,r)=>Math.max(m,r.median),-Infinity);
  const sum=rows.reduce((s,r)=>s+Math.exp(r.median-max),0);
  rows.forEach((r,i)=>{
    r.prob=Math.exp(r.median-max)/sum;
    if(i)r.first=r.mean-rows[i-1].mean;
    if(i&&i<rows.length-1){
      r.second=Math.abs((rows[i+1].mean-r.mean)-r.first);
      r.delta=r.second/r.sd;
      if(!Number.isFinite(r.delta))throw Error('Cannot calculate ΔK at K='+r.k+'.');
    }
  });
  return rows;
}
function graph(rows,key,title,color){
  const data=rows.filter(r=>r[key]!=null);
  const peak=data.reduce((m,r)=>Math.max(m,r[key]),0);
  const high=key==='prob'||!peak?1:peak*1.08;
  const best=data.filter(r=>r[key]===peak).map(r=>r.k).join(', ');
  const x=i=>94+660*i/(rows.length-1),y=v=>294-225*v/high;
  let svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 800 355" width="800" height="355" font-family="Helvetica,Arial,sans-serif" font-size="14" fill="#24342d"><rect width="800" height="355" fill="white"/><text x="24" y="32" font-size="19" font-weight="bold">'+title+'</text>';
  for(let j=0;j<=5;j++){
    const v=high*j/5;
    svg+='<path d="M94 '+y(v)+'H754" stroke="#dce3dc"/><text text-anchor="end" x="82" y="'+(y(v)+5)+'">'+Number(v.toPrecision(4))+'</text>';
  }
  const points=[];
  rows.forEach((r,i)=>{
    if(i%Math.ceil(rows.length/14)===0||i===rows.length-1)svg+='<text x="'+x(i)+'" y="318" text-anchor="middle">'+r.k+'</text>';
    if(r[key]!=null)points.push([x(i),y(r[key]),r]);
  });
  svg+='<polyline fill="none" stroke="'+color+'" stroke-width="2.5" points="'+points.map(([a,b])=>a+','+b).join(' ')+'"/>';
  for(const [a,b,r] of points)svg+='<circle cx="'+a+'" cy="'+b+'" r="'+(r[key]===peak?6:4)+'" stroke="white" fill="'+color+'"><title>K='+r.k+' · '+r[key]+'</title></circle>';
  svg+='<text x="424" y="345" text-anchor="middle">K</text></svg>';
  return {title:title+' — best K = '+best,svg,key,best};
}
async function calculate({file,format}){
  const progress=progress=>self.postMessage({progress});
  if(!file||!file.size)throw Error('Choose a nonempty input file.');
  if(file.size>MAX_UPLOAD)throw Error('Input exceeds 102.4 MB.');
  const zipMode=format==='structure',groups=new Map();
  function add(k,v,where){
    if(!Number.isSafeInteger(k)||k<1||!Number.isFinite(v))throw Error(where+' needs a positive integer K and a numeric log probability.');
    if(!groups.has(k))groups.set(k,[]);
    groups.get(k).push(v);
  }
  if(zipMode){
    validateUploads(file);
    progress('Reading STRUCTURE reports…');
    let count;
    for await(const {bytes,name} of unpack(uploadName(file),await file.arrayBuffer())){
      const text=new TextDecoder().decode(bytes);
      if(!/Run parameters/i.test(text))throw Error(name+' needs a full STRUCTURE report with run parameters.');
      const n=Number(text.match(/(\d+)\s+individuals\b/i)?.[1]);
      if(!Number.isSafeInteger(n)||n<1||count!==undefined&&n!==count)throw Error(name+' has a missing or inconsistent individual count.');
      count=n;
      const k=Number(text.match(/(\d+)\s+populations assumed/i)?.[1]);
      const v=Number(text.match(/Estimated Ln Prob of Data[ \t]*=[ \t]*([^\s]+)/i)?.[1]);
      if(!Number.isFinite(v))throw Error(name+' needs a numeric Estimated Ln Prob of Data.');
      add(k,v,name);
    }
  }else{
    progress('Reading log probabilities…');
    const lines=(await checkedText(file)).split(/\r\n?|\n/);
    lines.forEach((line,i)=>{
      if(!line.trim())return;
      const p=line.trim().split(/\s+/);
      if(p.length!==2||!p.every(v=>/^[+-]?\d+(?:\.\d+)?$/.test(v)))throw Error('Row '+(i+1)+' needs two numbers, K and log probability. Remove headers.');
      add(+p[0],+p[1],'Row '+(i+1));
    });
  }
  progress('Calculating Evanno ΔK and median-based probabilities…');
  const rows=estimate(groups,zipMode?4:3);
  const figures=[graph(rows,'delta','Evanno ΔK','#336847'),graph(rows,'prob','Pritchard Pr(K = k)','#285b94')];
  const zip=new JSZip();
  const tsv=['K\tRuns\tMean\tSample SD\tMedian\tL prime\tAbsolute L double prime\tDelta K\tPr(K=k)',...rows.map(r=>[r.k,r.n,r.mean,r.sd,r.median,r.first,r.second,r.delta,r.prob].join('\t'))].join('\n')+'\n';
  zip.file('best-K.tsv',tsv);
  zip.file('summary.txt',figures.map(f=>f.title).join('\n')+'\n');
  zip.file('log_prob.txt',rows.map(r=>groups.get(r.k).map(v=>r.k+'\t'+v).join('\n')).join('\n')+'\n');
  for(const f of figures)zip.file(f.key+'.svg',f.svg);
  return {rows,figures,tsv,blob:await zip.generateAsync({type:'blob',compression:'DEFLATE'})};
}
self.onmessage=async ({data})=>{
  try{self.postMessage(await calculate(data))}
  catch(e){self.postMessage({error:e.message||String(e)})}
};
