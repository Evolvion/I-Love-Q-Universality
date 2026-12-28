'use strict';
(() => {
  const $ = id => document.getElementById(id);
  const solver=stellarSolver;
  function sign(x,digits=3) {
    const y=Math.abs(x).toFixed(digits);
    return (+y===0?'':(x<0?'−':'+'))+y;
  }
  function delta(x) {
    const ppm=x*1e6;
    if(Math.abs(ppm)<.01) return '<0.01 ppm';
    if(Math.abs(ppm)<100)return sign(ppm,2)+' ppm';
    return sign(x*100,4)+'%';
  }
  function tableRow(tbody, label, values){
    const row=tbody.insertRow();
    const h=document.createElement('th');
    h.scope='row'; h.textContent=label;
    row.append(h);
    for(const text of values) row.insertCell().textContent=text;
  }
  function circle(id,rad) { $(id).setAttribute('r',rad); }
  function marker(side,rad,dir) {
    const x=270+dir*.77*rad, y=182-Math.sqrt(1-.77**2)*rad;
    const pin=$('pin'+side);
    pin.setAttribute('cx',x);pin.setAttribute('cy',y);
    $('line'+side).setAttribute('d','M'+x+' '+y+' L'+(270+dir*148)+' 86H'+(270+dir*250));
  }
  function interior(ref,alt) {
    const scale=143/ref.R, right=scale*alt.R;
    circle('edgeR',right);circle('diskR',right);
    circle('jump',ref.rout*scale);
    const mid=(alt.rin+alt.rout)*scale/2;
    circle('ramp',mid);
    $('ramp').setAttribute('stroke-width',alt.width*scale);
    marker('L',ref.rout*scale,-1);marker('R',mid,1);
    // Faint contours of equal enclosed-mass fraction from the integration.
    for(const [side,r] of [['L',ref],['R',alt]]) {
      const curves=[];
      let j=0;
      for(let f=.05;f<1;f+=.05){
        while(j<r.samples.length-1 && r.samples[j].m < f*r.M) j++;
        const rad=r.samples[j].r*scale;
        curves.push('<circle cx="270" cy="182" r="'+rad+'" fill="none" stroke="#fff" opacity=".16" stroke-width=".62"/>');
      }
      $('shell'+side).innerHTML=curves.join('');
    }
    $('width').textContent=(alt.width*1000).toFixed(1)+' m';
    $('fraction').textContent=(100*alt.width/alt.R).toFixed(2)+'%';
    $('layerText').textContent=(100*alt.width/alt.R).toFixed(2)+'% of R';
    $('clock').textContent=alt.lapse.toFixed(5);
    $('crossDesc').textContent='The left model has a 10% density jump. The right model has a continuous layer '+(alt.width*1000).toFixed(1)+' metres thick.';
  }
  function chart(r) {
    const x=u=>41+444*u,y=v=>179-164*v;
    const at=(u,v)=>x(u).toFixed(3)+','+y(v).toFixed(3);
    const out=[];
    const line=(d,style)=>out.push('<path d="'+d+'" '+style+'/>');
    const txt=(a,b,t,anchor='end')=>out.push('<text x="'+a+'" y="'+b+'" text-anchor="'+anchor+'">'+t+'</text>');
    for (const k of [0,.25,.5,.75,1]) {
      line('M41 '+y(k)+'h444','stroke="#d9e3df"');
      txt(34,y(k)+5,k);
    }
    for(const [a,b] of [[0,.25],[.25,1]]){
      const ps=Array.from({length:101},(_,i)=>{
        const u=a+(b-a)*i/100;
        const w=i===0 && a===.25?.75-1e-10:1-u;
        return at(u,solver.floor(w));
      }).join('L');
      line('M'+at(a,0)+'L'+ps+'L'+at(b,0)+'Z','fill="#f7e9de"');
      line('M'+ps,'fill="none" stroke="#ad4921" stroke-width="2.1" stroke-dasharray="5 3"');
    }
    const coords=r.samples.filter((v,i)=>i%3===0).map(e=>at(e.y,e.q));
    line('M'+at(0,1)+'L'+coords.join('L')+'L'+at(1,0),'fill="none" stroke="#086762" stroke-width="2.8"');
    txt(41,204,'Centre','start');txt(263,204,'Depth coordinate  1 − w','middle'); txt(485,204,'Surface');
    $('chart').innerHTML=out.join('');
  }
  function estimates(alt,chosen){
    const pass=alt.lowA>=.125 && alt.highA<=.5625 && alt.minGap>=-1e-7 && alt.maxQ<=1+1e-7;
    const grade=$('grade');
    grade.textContent=chosen==='light'?'Inside the proved class':(pass?'Passes the sampled profile test':'Outside the profile bounds');
    grade.classList.toggle('out',!pass);
    const detail=chosen==='light'?'The light case has a separate interval proof.':
      (pass?'This is a numerical screen of the chosen star.':'The percentage guarantee cannot be inferred here.');
    $('profileText').textContent='Sampled A ranges from '+alt.lowA.toFixed(4)+' to '+alt.highA.toFixed(4)+'. '+detail;
    $('lambda').textContent='Prediction from Λ = '+alt.lambda.toFixed(5);
    $('estimates').replaceChildren();
    const estimate=solver.predict(alt.lambda);
    for (const [k,name] of [['I','Ī'],['Q','Q̄']])
      tableRow($('estimates'),name,[alt[k].toFixed(5),estimate[k].toFixed(5),sign(100*(estimate[k]/alt[k]-1))+'%']);
    chart(alt);
  }
  function update() {
    const pos=Number($('slider').value);
    const chosen=pos===0?'light':pos===622?'heavy':(1399+pos)/1000;
    const law=document.querySelector('input[name="layer"]:checked').value;
    const match=typeof chosen==='string';
    const {ref,alt}=solver.pair(law,chosen);
    const label=ref.M.toFixed(match?6:3)+' M☉';
    $('mass').textContent=label;
    $('slider').setAttribute('aria-valuetext',label);
    for(const button of document.querySelectorAll('button[data-pos]'))
      button.setAttribute('aria-pressed', Number(button.dataset.pos)===pos);
    $('results').replaceChildren();
    for(const [key,name] of [['R','R (km)'],['lambda','Λ'],['I','Ī'],['Q','Q̄']]) {
      const diff=key==='R'?(alt.R-ref.R)*1000:alt[key]/ref[key]-1;
      const change=key==='R'?(Math.abs(diff)<.001?'<0.001 m':sign(diff)+' m'):delta(diff);
      tableRow($('results'),name,[ref[key].toFixed(5),alt[key].toFixed(5),change]);
    }
    interior(ref,alt);
    estimates(alt,chosen);
    $('verdict').textContent= match?'An exact match exists for this star':'The same laws at a different mass';
    $('interpretation').textContent= match?
      ('The proof restores '+(law==='SLy22'?'five quantities for both masses.':'seven quantities, including central enthalpy and baryon number.')+' Displayed values are numerical.') :
      'The two equations of state are held fixed. Only the central pressures change. The finite-layer proof covers the two marked masses.';
  }
  let frame=0;
  function refresh(){
    cancelAnimationFrame(frame);
    frame=requestAnimationFrame(()=>{
      try { update(); }
      catch (error) {
        $('verdict').textContent='Numerical solution unavailable';
        $('interpretation').textContent='Reset the selection to try again.';
        $('results').replaceChildren();$('estimates').replaceChildren();
        console.error(error);
      }
    });
  }
  $('slider').addEventListener('input',refresh);
  for(const btn of document.querySelectorAll('button[data-pos]')) btn.addEventListener('click',()=>{
    $('slider').value=btn.dataset.pos; refresh();
  });
  for(const radio of document.querySelectorAll('input[name=layer]'))radio.addEventListener('change',refresh);
  $('reset').addEventListener('click',()=>{
    $('slider').value=0;
    document.querySelector('[value=SLy22]').checked=true; refresh();
  });
  refresh();
})();
