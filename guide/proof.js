/* Step numbers follow the verification appendix. Demos illustrate the argument.
   Only the simulator and the two examples labelled as integrations solve stars. */
(function(host) {
  "use strict";
  const steps=[
    {
      pdfPage:7, short:"Five numbers at the cut", paper:"eq-2", lean:"Flow.project", ref:"Eq. (2)",
      title:"What must the core tell the mantle?",
      intro:"Cut a spherical star at a known pressure. The mantle needs the mass and radius at the cut. For tides and rotation it needs three more numbers. The trick is choosing the third one so it carries no arbitrary part of the solution.",
      reason:"Both metric pairs obey the same homogeneous equations. Adding any multiple of the tidal pair to the forced pair leaves v₂ − U h₂ unchanged because U = vᴴ/hᴴ. After division by the spin normalization, this gives B. The three response variables U, η and B pass continuously through an equilibrium density jump. Only their rates change.",
      scope:"Lean checks the projection given the two metric systems. S1 derives the equations and spells out the matching conditions.",
      example:"Slide along the tidal direction", detail:"This is a geometric illustration. The coordinates are arbitrary. The fixed intercept is the numerator of B.",
      demo(box){
        slider(box,"Added multiple", -1,1,.05,0,(a)=>{
          const x=1+2*a,y=1.5-a;
          return [a.toFixed(2),`<svg class="demo-graphic" viewBox="0 0 480 185" role="img" aria-label="The moving point stays on a straight line with vertical intercept two">
            <path d="M25 156H462 M160 12V175" stroke="#92aaa9" fill="none"/>
            <path d="M55 18.5L440 156" stroke="#b85127" stroke-width="2.3" stroke-dasharray="6 4"/>
            <path d="M160 156L${160+70*x} ${156-50*y}" stroke="#0a6964" stroke-width="3"/>
            <circle cx="160" cy="56" r="5" fill="#b85127"/><circle cx="${160+70*x}" cy="${156-50*y}" r="6" fill="#07605a"/>
            <g font-size="15" fill="#1e3d43"><text x="169" y="24">v₂</text><text x="441" y="147">h₂</text>
            <text x="174" y="48" fill="#973a1b">2</text></g></svg>
            <div class="equation-strip"><span>h₂ = ${x.toFixed(2)}</span><span>v₂ = ${y.toFixed(2)}</span><b>v₂ + ½ h₂ = ${(y+.5*x).toFixed(2)}</b></div>`];
        },"Here the tidal pair is (2, −1), so U = −½. Move the green point by adding a multiple of that pair.");
      }
    },
    {
      pdfPage:8, short:"A positive gap", paper:"eq-4", lean:"Universality.signed", ref:"Eq. (4)",
      title:"Which way does relativity move the relation?",
      intro:"For a nonincreasing mean density, the combination (Q̄ − 1) Ī² − Λ has a definite positive sign. The easiest place to see why is inside the star.",
      reason:"The surface gap is proportional to E(R). Multiply E by a positive weight to cancel the term proportional to E in its radial equation. The product starts at zero and receives a positive contribution on each smooth interval. Continuity carries the sign through the interfaces.",
      scope:"The sign alone gives no percentage bound. Lean propagates positivity under stated hypotheses. The rational calculation in theory/sign.py supplies the source inequality.",
      example:"Evaluate the gap in the two models", detail:"The browser integrates the sharp reference law. These two examples illustrate the sign. The integrating-factor argument is what establishes it in general.",
      demo(box){
        choices(box,["Light match","Heavy match"],i=>{
          const x=stellarSolver.pair("SLy22",i?"heavy":"light").ref;
          const product=(x.Q-1)*x.I**2;
          return metrics("(Q̄ − 1) Ī²",product.toFixed(4),"Λ",x.lambda.toFixed(4))+
            strip(`Gap = <b>+${(product-x.lambda).toFixed(4)}</b>`);
        });
      }
    },
    {
      pdfPage:9, short:"Test the two endpoints", paper:"eq-7", lean:"Flow.endpoints", ref:"Eq. (7)",
      title:"How can two densities cover a whole interval?",
      intro:"Freeze the other variables at a proposed boundary. The outward rate relative to that boundary is an affine function of the local density ratio q. Two endpoint rates determine every rate between them.",
      reason:"Write the local density as a mixture of its lowest and highest allowed values. The contact rate is the same mixture of the two rates. If both point inward, every mixture points inward. A separate quadratic dependence on the spin variable v requires a chord correction. The proof checks that dependence too.",
      scope:"The illustration uses example rates. The actual comparison checks the unscaled field first and establishes an inward sign near a contact. The compactness and depth condition on A remains necessary for Theorem 1.",
      example:"Move between the endpoint rates", detail:"The floor is evaluated at w = 0.8 from Eq. (7). The two positive rates are illustrative. No model is assumed to follow either endpoint throughout the star.",
      demo(box){
        const lo=stellarSolver.floor(.8);
        slider(box,"Weight on the dense endpoint",0,100,1,50,n=>{
          const f=n/100,q=(1-f)*lo+f,rate=(1-f)*.08+f*.32;
          return [n+"%",`<div class="legend-row"><span>q₀ = ${lo.toFixed(4)}</span><span>q = 1</span></div>`+
            metrics("Density ratio q",q.toFixed(4),"Inward rate",rate.toFixed(4))+
            strip(`${100-n}% × 0.08 + ${n}% × 0.32 = <b>${rate.toFixed(4)}</b>`)];
        });
      }
    },
    {
      pdfPage:10, short:"From signs to percentages", paper:"eq-9", lean:"Surface.forward", ref:"Eq. (9)",
      title:"Where do 0.55% and 0.99% come from?",
      intro:"Follow the two spin responses at the same tidal coordinate. The proof confines them between comparison surfaces over 96 adjoining depth intervals. Vacuum matching converts the final bounds into errors in the logarithms.",
      reason:"At the surface the inertia decreases with v and the quadrupole increases with L. This lets us use endpoint tests for each response. A bound b on the absolute log error gives a prediction ratio between exp(−b) and exp(b). The larger possible relative error is exp(b) − 1.",
      scope:"Surface.forward combines entry, a verified route and four exterior tests. The 2,532 interior sign checks and the exterior enclosures are separate calculations. The percentages apply only under the full profile test.",
      example:"Convert the logarithmic error", detail:"These are the more conservative of the two sets of exterior bounds in S4. The denominator of each fractional error is the true response.",
      demo(box){
        choices(box,["Moment of inertia","Quadrupole"],i=>{
          const b=[.00548,.00985][i];
          return metrics("Logarithmic limit",b.toFixed(5),"Largest error bound",(100*Math.expm1(b)).toFixed(6)+"%")+
            strip(`100 × (e<sup>${b}</sup> − 1) < <b>${i?"0.99":"0.55"}%</b>`);
        });
      }
    },
    {
      pdfPage:11, short:"Which stars qualify?", paper:"fig-1", lean:"", ref:"Figure 1",
      title:"What happens outside the profile test?",
      intro:"A sufficient condition works in one direction. If a model passes, the theorem gives the error limits. If it fails, one has to look at the responses themselves.",
      reason:"Fourteen piecewise polytropes cover the full mass range. Six other laws have excluded intervals. Two of these, H3 and ALF3, also have admitted intervals. Separately, 1,052 of 1,604 tabulated stars pass the profile test. Of the 552 outside, 473 still meet both targets.",
      scope:"These counts describe the selected equations of state and sampling scheme. They do not measure the fraction of observed stars satisfying the hypotheses. S5 and the archived data provide the evidence here.",
      example:"Inspect the tabulated sample", detail:"A miss means that at least one of the two prediction errors exceeds the target. Each row counts configurations, which can share a matter law.",
      demo(box){
        choices(box,["All models","Target masses","Intermediate pressures","Grid endpoints"],i=>{
          const [all,inside,bad]=[[1604,1052,79],[802,554,15],[656,498,6],[146,0,58]][i];
          return metrics("Inside the screen",inside+" / "+all,"Outside the screen",(all-inside)+" / "+all)+
            `<p>Of the ${inside} inside, <strong>0</strong> miss a target. Outside, <strong>${bad}</strong> miss at least one and <strong>${all-inside-bad}</strong> meet both.</p>`;
        });
      }
    },
    {
      pdfPage:12, short:"An unavoidable error", paper:"eq-10", lean:"Universality.equal_tide", ref:"Eq. (10)",
      title:"Can a better formula always reach one percent?",
      intro:"Two stars can have the same mass and tide and different quadrupoles. Even the best common prediction must make a mistake for at least one of them.",
      reason:"The star with the lower quadrupole favours a lower guess. The other favours a higher one. Their fractional errors balance at the harmonic mean. S6 proves the tides coincide somewhere inside a pressure bracket and bounds the quadrupoles over that entire bracket.",
      scope:"These are extreme self-bound models. The low member of each pair has sound speed equal to the speed of light. Pair R has continuous interior density. In J the high member at central pressure 0.73 lies beyond a declining mass segment. The interface prescription matters for stability.",
      example:"Try to beat the best common guess", detail:"These are the closest allowed quadrupoles from the S6 enclosures. Using the rounded paper table instead could overstate the precision of the calculation.",
      demo(box){
        choices(box,["Pair R","Pair J"],i=>{
          const [a,b]=i?[4.3510354,4.4395672]:[4.0757273,4.1666705];
          return `<p>Lower value ${a} · Higher value ${b}</p><div id="guess"></div>
            <button type="button" class="outline" id="balance">Balance the errors</button>`;
        },i=>{
          const [a,b]=i?[4.3510354,4.4395672]:[4.0757273,4.1666705];
          const best=2*a*b/(a+b);
          slider(box.querySelector("#guess"),"Common guess", -100,100,1,0,t=>{
            const h=best+(t/100)*(t<0?best-a:b-best);
            const left=Math.abs(h/a-1)*100,right=Math.abs(h/b-1)*100;
            return [h.toFixed(6),metrics("Error at lower value",left.toFixed(5)+"%","Error at higher value",right.toFixed(5)+"%")+
               `<p>Worst error <strong>${Math.max(left,right).toFixed(5)}%</strong>. The minimum is ${(100*(b-a)/(a+b)).toFixed(5)}%.</p>`];
          });
          box.querySelector("#balance").onclick=()=>{
            const input=box.querySelector("input");
            input.value=0;input.dispatchEvent(new Event("input"));
          };
        });
      }
    },
    {
      pdfPage:14, short:"Seven independent controls", paper:"rank", lean:"Rank.lower", ref:"Rank argument",
      title:"How can the core repair seven changes at once?",
      intro:"Smoothing the jump perturbs the state at the cut. Two background quantities and three responses must return to their old values. Including enthalpy and baryon number raises the count to seven.",
      reason:"Changing density at a single pressure gives one direction of change. Moving that pressure through a central annulus produces a family of directions. A nonzero determinant shows that seven independent ones can be chosen. The first coefficient that survives in the determinant is d₇, multiplying the tenth power of the expansion variable.",
      scope:"Lean bounds the explicit polynomial and formalizes the implications of the rank and localization hypotheses. Identifying that polynomial with the determinant coefficient requires the separate recurrence in S7.",
      example:"Why check 420 coefficients?", detail:"The polynomial −c₀⁶d₇ has bidegree (19, 6). A Bernstein expansion uses 20 × 7 coefficients on each of three β intervals. Their positive lower bound forces d₇ below zero for positive c₀.",
      demo(box){
        choices(box,["0 to ¼","¼ to ½","½ to 1"],i=>{
          const beta=5/19;
          return metrics("Coefficients in this interval","140","Proved lower bound","1 / 2,500")+
            `<p>For Γ = 3.8, β = 5/19 ≈ ${beta.toFixed(5)}. The reference families fall in the ${i===1?"selected":"middle"} interval.</p>`;
        });
      }
    },
    {
      pdfPage:15, short:"One law for a finite list", paper:"theorem-2", lean:"Restoration.hide", ref:"Theorem 2",
      title:"Why does one law work for several stars?",
      intro:"Sort the stars by central pressure. Each new star reaches a pressure band that every earlier star misses. Adjusting the matter law in that band preserves all earlier matches.",
      reason:"Each band supplies seven independent controls. In the derivative of the simultaneous matching problem the blocks above the diagonal vanish, and the diagonal blocks are invertible. The implicit function theorem then restores the data for sufficiently small widths. A single law fits the chosen catalogue.",
      scope:"The finite list comes first. The matter law and the allowed width can change with the list. The argument applies to the two stated families and gives no single positive width for every possible list.",
      example:"Choose a pressure band to change", detail:"This schematic uses three increasing central pressures. The highlighted column shows which stars reach the selected band. Each diagonal block represents seven controls.",
      demo(box){
        choices(box,["Band 1","Band 2","Band 3"],i=>{
          const rows=[0,1,2].map(j=>`<tr><th scope="row">Star ${j+1}</th>${[0,1,2].map(k=>
            `<td class="${k===i?"picked":""}">${j>=k?"Reaches":"Spared"}</td>`).join("")}</tr>`).join("");
          return `<table class="triangle"><thead><tr><th>Pressure ↑</th><th>Band 1</th><th>Band 2</th><th>Band 3</th></tr></thead><tbody>${rows}</tbody></table>
            <p>${["All three stars can respond to the first adjustment.","Star 1 never reaches band 2. Its data stay fixed.","Only star 3 reaches band 3. The first two matches survive."][i]}</p>`;
        },null,1);
      }
    },
    {
      pdfPage:16, short:"Stability through a layer", paper:"baryons", lean:"Layer.eliminate", ref:"Stability assumptions",
      title:"What happens when the layer becomes thin?",
      intro:"The density changes by a finite amount in a shrinking pressure interval. Its derivative can become very large. An appropriate change of variable cancels that term in the radial perturbation equation.",
      reason:"In Uₛ = Wₛ − 1/(gH), the two terms containing the density derivative cancel. The remaining rate in fractional layer position is proportional to the pressure width. The limiting transfer, including a residual rapid jump, recovers the original change. The sign of the physical radial-mode problem uses an additional energy argument.",
      scope:"Lean checks the cancellation and conditional transfer estimates. The energy identity, interface assumptions, positive solution and physical stability margins are analytical and interval checks in S9.",
      example:"Inspect the singular term", detail:"These are illustrative units with g = H = 1. Only the terms proportional to bₛ are shown. The regular terms in the actual equation remain.",
      demo(box){
        slider(box,"Density rate bₛ",1,1000,1,100,value=>[String(value),
          metrics("Contribution to Wₛ′","+"+value,"Contribution from −1/(gH)","−"+value)+strip(`Singular part of Uₛ′ = <b>0</b>`)]);
      }
    },
    {
      pdfPage:17, short:"Layers of finite thickness", paper:"layers", lean:"Layer.sly_width", ref:"Two finite layers",
      title:"How thick can the replacement be?",
      intro:"Two explicit continuous laws reproduce the exterior data of the same two reference stars. The wider replacement matches five quantities per star. The narrower one also matches central enthalpy and baryon number.",
      reason:"The same pressure interval appears at different radii in the two stars. Hydrostatic balance sets the lapse change across the layer. The larger local gravity gradient in the heavier star achieves that change over a smaller radial fraction.",
      scope:"The browser integrates decimal approximations. The S10 interval calculation encloses a fixed point in a coefficient box and establishes exact matching. The linked Lean result checks the outer slope threshold for the chosen taper only.",
      example:"Compare the two radial widths", detail:"Run the same continuous law at the light and heavy endpoints. The pressure width is a fraction of transition pressure. The radial width is a fraction of each star’s radius.",
      demo(box){
        choices(box,["22% pressure interval","4% pressure interval"],i=>{
          const describe=name=>{
            const x=stellarSolver.pair(i?"SLy04":"SLy22",name).alt;
            return (1000*x.width).toFixed(2)+" m · "+(100*x.width/x.R).toFixed(2)+"%";
          };
          return metrics("Light star",describe("light"),"Heavy star",describe("heavy"))+
            '<p><a href="#experiment">Compare both stars in the simulator →</a></p>';
        });
      }
    },
    {
      pdfPage:18, short:"What Lean checks", paper:"verification", lean:"Audit", ref:"Verification",
      title:"Which claims can a reviewer check in Lean?",
      intro:"Separate the mathematical implication, the physical inputs and the numerical evaluations. The formal source shows exactly how much the implication assumes.",
      reason:"For example, Surface.forward takes a valid comparison route and endpoint tests. Its conclusion gives both relative error bounds. A reviewer can inspect these hypotheses, then follow S3 and S4 for the construction and external evaluation of the route.",
      scope:"The source reader displays the files used by the local Lean project. It does not execute the kernel. The project audit checks the transitive axiom dependencies of its twelve modules. A build leaves the physical assumptions and external calculations open to review.",
      example:"Choose a claim to trace", detail:"The statement view shows the inputs. The proof view includes the argument. Open the full file to inspect definitions and imports.",
      demo(box){
        const links=[
          ["Surface.forward","both relative error bounds","S3–S4 supply the panel and exterior checks."],
          ["Universality.equal_tide","the prediction obstruction","S6 supplies the crossing and quadrupole enclosures."],
          ["Restoration.hide","one simultaneous adjustment","S7–S9 supply the physical control map, regularity and stability arguments."],
          ["Layer.sly_width","the taper threshold","S10 establishes the actual finite matches through an external interval check."]
        ];
        choices(box,["Prediction","Error floor","Restoration","Finite layer"],i=>{
          const [route,claim,required]=links[i];
          return `<p>Inspect <a href="#review/${route}"><code>${route}</code></a> for ${claim}. ${required}</p>`;
        });
      }
    }
  ];
  function metrics(label,a,other,b){
    return `<dl class="split-metrics"><div><dt>${label}</dt><dd>${a}</dd></div><div><dt>${other}</dt><dd>${b}</dd></div></dl>`;
  }
  function strip(content){return `<div class="equation-strip">${content}</div>`;}
  function slider(box,label,min,max,step,value,render,copy=""){
    box.innerHTML=`${copy?"<p>"+copy+"</p>":""}<div class="control-label"><label for="demo-slider">${label}</label><output for="demo-slider"></output></div>
      <input id="demo-slider" type="range" min="${min}" max="${max}" step="${step}" value="${value}"><div class="result"></div>`;
    const input=box.querySelector("input"),target=box.querySelector(".result");
    const show=()=>{
      const [display,html]=render(Number(input.value));
      box.querySelector("output").value=display;
      input.setAttribute("aria-valuetext",display);
      target.innerHTML=html;
    };
    input.oninput=show;show();
  }
  function choices(box,labels,render,after=null,initial=0){
    box.innerHTML='<div class="choice-row">'+labels.map(s=>`<button type="button">${s}</button>`).join("")+
        '</div><div class="choice-answer" aria-live="polite"></div>';
    const buttons=[...box.querySelectorAll("button")];
    const show=i=>{
      buttons.forEach((b,j)=>b.setAttribute("aria-pressed",j===i?"true":"false"));
      box.querySelector(".choice-answer").innerHTML=render(i);
      if(after)after(i);
    };
    buttons.forEach((button,j)=>button.onclick=()=>show(j));show(initial);
  }
  const evidence={
    2:["theory/sign.py","Rational source check"],
    3:["theory/mechanism/CERTIFICATE.md","Comparison certificate"],
    4:["theory/mechanism/verify_unified.py","Certificate driver"],
    5:["validation/public_case/README.md","External example"],
    6:["theory/mechanism/LIMITS.md","Matching intervals"],
    7:["theory/rank_pressure.py","Pressure recurrence"],
    8:["theory/CATALOGUE.md","Catalogue proof"],
    9:["theory/RADIAL.md","Stability argument"],
    10:["theory/mechanism/layers/check.cpp","Interval verifier"]
  };
  function mount(el,part){
    const n=/^s([1-9]|10|11)$/.test(part)?Number(part.slice(1)):1;
    const item=steps[n-1];
    const groups={1:"The shared equations",3:"Forward prediction",7:"Inverse inference",11:"Verification"};
    const items=steps.map((s,i)=>`${groups[i+1]?"<h3>"+groups[i+1]+"</h3>":""}<a href="#proof/s${i+1}" ${n===i+1?'aria-current="step"':""}><span class="num">S${i+1}</span>${s.short}</a>`).join("");
    const options=steps.map((s,i)=>`<option value="s${i+1}" ${n===i+1?"selected":""}>S${i+1} · ${s.short}</option>`).join("");
    const {icon}=host.Actions;
    const formal=item.lean?`<a class="link" href="#review/${item.lean}">${icon("code")} ${n===11?"Lean audit":"Lean source"}</a>`:
      '<a class="link" href="validation/results/coverage.csv">Sample data · CSV ↗</a>';
    el.innerHTML=`<div class="reader">
      <aside class="contents"><div class="eyebrow">Proof guide</div><div class="chapters">${items}</div>
        <label class="picker">Choose a step<select id="proof-step">${options}</select></label>
        <a class="link how" href="#review/reproduce">Run the checks ${icon("forward")}</a></aside>
      <article class="studio"><div class="lesson-head"><span class="eyebrow">Step ${n} of ${steps.length} &nbsp; / &nbsp; S${n}</span>
        <a class="link" href="I-Love-Q-Universality.pdf#page=${item.pdfPage}" target="_blank" rel="noopener">PDF · S${n} ${icon("out")}</a></div>
        <h1 tabindex="-1">${item.title}</h1><p class="lead">${item.intro}</p>
        <div class="proof-links"><a class="link" href="letter.html#${item.paper}">${icon("paper")} Paper · ${item.ref}</a>
          <a class="link" href="appendix.html#s${n}">Derivation · S${n} ${icon("forward")}</a>${formal}</div>
        <section class="lesson-box"><div class="example-area"><h2>${item.example}</h2><div id="demo"></div></div>
          <p class="detail">${item.detail}</p></section>
        <section class="reason"><h2>The argument</h2><p>${item.reason}</p></section>
        <section class="scope"><h2>What to verify</h2><p>${item.scope}</p>
          <div class="proof-links"><a class="link" href="appendix.html#s${n}">Read the full derivation in S${n} →</a>
          ${evidence[n]?`<a class="link" href="${evidence[n][0]}">${evidence[n][1]} ↗</a>`:""}</div></section>
        <div class="nextprev">
          ${n>1?`<a class="link" href="#proof/s${n-1}">← Previous</a>`:""}
          ${n<steps.length?`<a class="link" href="#proof/s${n+1}">Next · ${steps[n].short} →</a>`:'<a class="link" href="#review">Open Lean review →</a>'}
        </div></article></div>`;
    el.querySelector("select").onchange=e=>location.hash="proof/"+e.target.value;
    item.demo(el.querySelector("#demo"));
  }
  host.ProofGuide={steps,evidence,mount};
})(globalThis);
