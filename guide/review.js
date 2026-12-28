/* The reader indexes the verbatim UTF-8 files bundled by sources.py. */
(function(host) {
  "use strict";
  const files=host.LeanSources;
  const modules=Object.keys(files);
  const esc=s=>String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;").replaceAll('"',"&quot;");
  // Keys are file and local declaration names, not necessarily fully qualified names.
  const topics=[
    ["Flow.project",1,"Project the spin response","The two metric systems enter as hypotheses. Differentiating the projected variable eliminates the arbitrary homogeneous solution."],
    ["Flow.gauge",1,"Add a homogeneous solution","The signed area of two vectors does not change when a multiple of the first vector is added to the second."],
    ["Universality.signed",2,"A positive response gap","Given continuous weighted data, a positive source across smooth phases and the exterior identification, the observable gap is strictly positive."],
    ["Flow.endpoints",3,"Test two densities","The two endpoint inequalities imply the entire affine density test at a fixed state. The endpoint signs themselves come from the comparison calculation."],
    ["Flow.chord",3,"Control the quadratic term","A convex quadratic can dip below both endpoint values. The chord estimate bounds how far it can dip over the whole interval."],
    ["Tube.Panel.encloses",3,"Keep the state inside","The input panel assumes continuity and a right-hand inward condition at active constraints. These hypotheses keep all the inequalities valid up to the end of the panel."],
    ["Tube.propagate",4,"Join adjoining panels","A route records the steps across a finite set of panels. Given a valid route and its entry condition, this theorem propagates the final conclusion."],
    ["Surface.forward",4,"The two percentage bounds","Given the route and the four endpoint tests in the surface data, both predicted responses satisfy the relative error bounds. Inspect Ends for the required exterior tests."],
    ["Prediction.relative",4,"Convert a log error","For each positive true response, a certified log limit implies its relative error tolerance. The constant and the prediction polynomial are defined in this file."],
    ["Prediction.harmonic_attains",6,"Best common prediction","The harmonic mean attains the smallest worst fractional error. The preceding theorem gives the matching lower bound for any predictor."],
    ["Universality.equal_tide",6,"Equal tide, different spins","A continuous crossing and enclosures across the bracket imply an exact equal-tide pair and a lower bound for any common prediction. The physical examples and mass scalings come from S6."],
    ["Rank.lower",7,"Sign of the rank polynomial","The proof checks a rational bound on an explicit bivariate polynomial. The calculation identifying the polynomial with the determinant coefficient remains external."],
    ["Directions.annulus",7,"Independent directions","The leading coefficient and transport hypotheses imply that moving a perturbation through a small annulus spans the required response space."],
    ["Restoration.block",7,"Seven available controls","Localization and the local jet hypotheses supply seven control directions with an invertible effect on the data at the cut."],
    ["Restoration.hide",8,"Restore one finite list","Local control maps, support restrictions, differentiability and an open admissible region imply a common adjustment for the specified catalogue."],
    ["Catalogue.common_width",8,"Choose a common width","The result holds for one fixed finite catalogue and a compact set of jump parameters. The width can depend on that catalogue."],
    ["Catalogue.five_points",8,"A five-point error floor","Two laws with identical observations and jumps of zero and ten percent force every estimator to miss one by at least five percentage points."],
    ["Number.coordinate",7,"The baryon coordinate","The scaled evolution identity follows from the mass, shell and normalization inputs. Check the thermodynamic assumptions separately."],
    ["Number.outer",8,"Transfer through a common mantle","The same outer integrand and matching inner data carry the baryon integral to the same final value."],
    ["Layer.eliminate",9,"Cancel the steep slope","Changing the dependent variable cancels the density derivative under the displayed equations. The radial stability argument needs further physical hypotheses."],
    ["Layer.thin",9,"Transfer across a thin layer","A bounded regular drift controls the change in the shifted variable across the layer. The uniform bound is an input."],
    ["Layer.sly_width",10,"Cost of the linear taper","For the chosen SLy taper, the outer sound-speed constraint gives a threshold of 38/175 for the relative pressure width. The finite matches are proved by a separate interval calculation."],
    ["Audit",11,"Audit the imports and axioms","The audit checks which project modules were imported and inspects every declaration’s transitive axiom dependencies. Open Run the checks to replay this locally."]
  ].map(([id,n,name,detail])=>({id,n,name,detail}));
  const groups={0:"Projection and sign",3:"Forward prediction",9:"Prediction limits",11:"Catalogue restoration",19:"Physical conditions",22:"Verification"};
  const firstLine=/^(?:(?:noncomputable|private|protected|partial|unsafe)\s+)*(theorem|lemma|def|structure|abbrev|instance|inductive)\s+([^\s(:{]+)/;
  const cache=new Map();
  function contents(file){
    if(cache.has(file))return cache.get(file);
    const lines=files[file].text.trimEnd().split("\n"),declarations=[];
    lines.forEach((s,i)=>{
      const match=s.match(firstLine);
      if(!match)return;
      let end=i;
      while(end+1<lines.length && (/^\s/.test(lines[end+1])||!lines[end+1]||/^(\||where\b)/.test(lines[end+1])))end++;
      while(end>i && !lines[end].trim())end--;
      declarations.push({symbol:match[2],kind:match[1],start:i,end});
    });
    const data={lines,declarations};
    cache.set(file,data);
    return data;
  }
  function locate(part){
    const id=part||topics[0].id;
    const [file,...rest]=id.split("."),symbol=rest.join(".");
    if(!modules.includes(file))return null;
    const {lines,declarations}=contents(file);
    const line=/^L[1-9]\d*$/.test(symbol)?Number(symbol.slice(1))-1:null;
    const decl=declarations.find(d=>d.symbol===symbol);
    if((line!==null&&line>=lines.length)||(line===null&&symbol&&!decl))return null;
    const known=topics.find(t=>t.id===id);
    const related=topics.find(t=>t.id.split(".")[0]===file);
    const label=line!==null?" · line "+(line+1):"";
    return {file,id,decl,line,lines,declarations,
      name:known?.name || id.split(".L")[0]+label,
      n:known?.n ?? related?.n,detail:known?.detail ??
        (decl?"Read the exact declaration in its source file. Use Full file to inspect the surrounding definitions and hypotheses.":
        "This is the bundled Lean source. Choose a declaration to inspect its hypotheses, or use the line numbers to share a precise location.")};
  }
  function region(t,mode){
    const full=mode==="file"||!t.decl;
    const start=full?0:t.decl.start;
    const raw=full?files[t.file].text:t.lines.slice(start,t.decl.end+1).join("\n");
    const text=mode==="statement"&&!full?raw.split(/:=\s*by\b|:=\s*\n/)[0].trimEnd():raw;
    return {start,text,lines:text.trimEnd().split("\n")};
  }
  function paint(line){
    if(/^\s*(?:--|\/-|\* |# )/.test(line))return '<span class="comment">'+esc(line)+'</span>';
    return esc(line).replace(/\b(theorem|noncomputable|structure|by|have|let|obtain|exact|apply|refine|intro|def|where|fun|rw|on_goal|calc|show|from|namespace|open|end|import|do|private|variable|constructor|simp|use|linarith|rintro|suffices|run_cmd|inductive|abbrev)\b/g,'<b>$1</b>');
  }
  function sidebar(active){
    const chapters=topics.map((q,j)=>
      (groups[j]?`<h3>${groups[j]}</h3>`:"")+`<a href="#review/${q.id}" ${q.id===active?'aria-current="step"':""}>${q.name}</a>`).join("");
    const opts=topics.map(q=>`<option value="${q.id}" ${q.id===active?"selected":""}>S${q.n} · ${q.name}</option>`).join("");
    return `<aside class="contents"><div class="eyebrow">Lean review</div>
      <div class="chapters topic-list">${chapters}</div>
      <label class="picker">Choose a result<select id="review-topic"><option value="">All results</option>${opts}</select></label>
      <a class="link how" href="#review/reproduce">Run the checks →</a></aside>`;
  }
  function reproduce(el){
    const jobs=[
      ["Check the published copy","Run in the repository root with Python 3.12 and Node installed. This checks links, documentation and archived numerical results.",
       "python3 -m venv .venv\n. .venv/bin/activate\npython3 -m pip install -r requirements.txt\nmake check"],
      ["Check the Lean implications","With Elan installed, fetch the pinned mathlib cache and run the build and dependency audit. Inspect the resulting hypotheses alongside S11.",
       "cd lean\nlake exe cache get\nmake formal\ncd .."],
      ["Replay the signs and enclosures","Install the C++ and arithmetic dependencies in REPRODUCE.md first. This runs the full certificate target, including the exterior, rank, matched-pair and finite-layer checks.",
       "make certificates"],
      ["Compare the stellar models","This runs separate numerical checks, including the two layers, the equal-mass sequence, stress cases and the external numerical example.",
       "make examples"]
    ];
    el.innerHTML=`<div class="reader">${sidebar("reproduce")}<article class="studio">
      <div class="lesson-head"><span class="eyebrow">Local verification</span><a class="link" href="#review/Audit">Lean audit →</a></div>
      <h1 tabindex="-1">Reproduce the results</h1>
      <p class="lead">Start in the root of a complete copy of the Paper 2 repository. These commands run on your computer. The source viewer only displays files.</p>
      <div class="proof-links"><a class="link" href="https://github.com/Evolvion/I-Love-Q-Universality" target="_blank" rel="noopener">Repository ↗</a>
        <a class="link" href="REPRODUCE.md">Reproduction instructions</a><a class="link" href="appendix.html#s11">Scope · S11</a></div>
      ${jobs.map(([name,detail,cmd],i)=>`<section class="step-instructions"><div class="row"><h2>${name}</h2><button class="outline" data-job="${i}">Copy</button></div><p>${detail}</p><pre><code>${esc(cmd)}</code></pre></section>`).join("")}
    </article></div>`;
    for(const b of el.querySelectorAll("[data-job]"))b.onclick=()=>host.Actions.copy(b,jobs[b.dataset.job][2]);
  }
  function mount(el,part){
    if(part==="reproduce")reproduce(el);
    else {
      const t=locate(part);
      if(!t){
        el.innerHTML='<div class="studio"><h1 tabindex="-1">Source location unavailable</h1><p class="lead">This link does not match the current edition. <a href="#review">Return to the proof index</a>.</p></div>';
        return;
      }
      sourceView(el,t);
    }
    const picker=el.querySelector("#review-topic");
    picker.onchange=e=>{if(e.target.value)location.hash="review/"+e.target.value;};
    const current=el.querySelector(".chapters [aria-current]");
    if(current)el.querySelector(".contents").scrollTop=Math.max(0,current.offsetTop-130);
  }
  function sourceView(el,t){
    const {icon,save,copy}=host.Actions;
    const step=host.ProofGuide.steps[t.n-1],f=files[t.file];
    const proof=t.decl && /^(lemma|theorem)$/.test(t.decl.kind);
    const jump=n=>"#review/"+t.file+".L"+(n+1);
    el.innerHTML=`<div class="reader">${sidebar(t.id)}
      <article class="studio">
        <div class="lesson-head"><span class="eyebrow">Lean 4 &nbsp; / &nbsp; Source reader</span><a class="link" href="#review/reproduce">Reproduce ${icon("forward")}</a></div>
        <h1 tabindex="-1">${esc(t.name)}</h1><p class="lead">${esc(t.detail)}</p>
        <div class="proof-links">
          ${step?`<a class="link" href="letter.html#${step.paper}">${icon("paper")} Paper · ${step.ref}</a>
          <a class="link" href="#proof/s${t.n}">Proof guide · S${t.n}</a>
          <a class="link" href="appendix.html#s${t.n}">Derivation · S${t.n} ${icon("forward")}</a>`:""}
        </div>
        <div class="file-locators">
          <label>File<select id="file-choice">${modules.map(k=>`<option ${k===t.file?"selected":""} value="${k}">${k}.lean</option>`).join("")}</select></label>
          <label>Declaration<select id="decl-choice" ${t.declarations.length?"":"disabled"}><option value="">Full file</option>${t.declarations.map(d=>`<option value="${esc(d.symbol)}" ${d===t.decl?"selected":""}>${esc(d.symbol)}</option>`).join("")}</select></label>
        </div>
        <div class="source-panel">
          <div class="source-head"><span class="file-path">${f.path}</span><span id="line-label"></span></div>
          <div class="source-tools">
            <div class="source-switch" role="group" aria-label="Source range">
              ${proof?'<button data-region="statement">Statement</button>':""}
              ${t.decl?`<button data-region="proof">${proof?"Proof":"Definition"}</button>`:""}
              <button data-region="file">Full file</button>
            </div>
            <button type="button" class="link" id="copy-code">${icon("copy")} Copy code</button>
          </div>
          <div class="code-view" id="code-view" role="region" aria-label="Lean source" tabindex="0"></div>
        </div>
        <div class="source-links"><button class="link" id="save-file">${icon("download")} Save ${t.file}.lean</button>
          <button class="link" id="copy-link">${icon("copy")} Copy link</button>
          <a class="link" href="https://github.com/Evolvion/I-Love-Q-Universality/blob/main/${f.path}#L${1+(t.decl?.start??t.line??0)}" target="_blank" rel="noopener">GitHub ↗</a></div>
        <details class="derivation"><summary>Scope and source integrity</summary>
          <p>These are the Lean declarations from the accompanying project. The statements assume the physical equations and other specified inputs. The interval enclosures and radial stability argument require separate review. This page displays the source without running Lean.</p>
          <p>There are ${modules.length-1} project modules and the <a href="#review/Audit">audit</a>. A single file needs its imports to build. The SHA-256 digest below refers to the entire unmodified file.</p>
          <code>${f.sha256}</code>
        </details>
      </article></div>`;
    const find=s=>el.querySelector(s),code=find("#code-view");
    find("#file-choice").onchange=e=>location.hash="review/"+e.target.value;
    find("#decl-choice").onchange=e=>location.hash="review/"+t.file+(e.target.value?"."+e.target.value:"");
    let currentText="";
    function render(mode) {
      const {start,text,lines}=region(t,mode);
      currentText=text;
      find("#line-label").textContent=`Lines ${start+1}–${start+lines.length}`;
      code.innerHTML=`<pre><code>${lines.map((line,i)=>{
        const at=start+i,marked=mode==="file"&&(t.decl?at>=t.decl.start&&at<=t.decl.end:at===t.line);
        return `<span class="cline${marked?" marked":""}"><a href="${jump(at)}" aria-label="Line ${at+1}">${at+1}</a><span>${paint(line)}</span></span>`;
      }).join("")}</code></pre>`;
      code.scrollLeft=0;
      const mark=code.querySelector(".marked");
      code.scrollTop=mark?Math.max(0,mark.offsetTop-45):0;
      el.querySelectorAll("[data-region]").forEach(b=>b.setAttribute("aria-pressed",b.dataset.region===mode));
    }
    el.querySelectorAll("[data-region]").forEach(b=>b.onclick=()=>render(b.dataset.region));
    find("#copy-code").onclick=e=>copy(e.currentTarget,currentText);
    find("#save-file").onclick=()=>save(t.file+".lean",f.text,"text/plain;charset=utf-8");
    find("#copy-link").onclick=e=>copy(e.currentTarget,"https://evolvion.github.io/I-Love-Q-Universality/index.html#review/"+t.id);
    render(proof?"statement":t.decl?"proof":"file");
  }
  host.LeanReview={topics,contents,locate,region,mount};
})(globalThis);
