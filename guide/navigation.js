/* Hash routes also work from a local checkout opened with file://. */
(() => {
  "use strict";
  const get=id=>document.getElementById(id);
  const title=document.title;
  const nav=[...document.querySelectorAll(".mast nav a")];
  const views={proof:ProofGuide,review:LeanReview};
  let view=null;

  function route(){
    const hash=location.hash.slice(1);
    const [page,...which]=hash.split("/");
    const next=Object.hasOwn(views,page)?page:"simulation";
    const old=view;
    view=next;
    for(const id of ["simulation","proof","review"]){
      get(id).hidden=id!==view;
      if(id!==view && id!=="simulation")get(id).replaceChildren();
    }
    const selected=view==="simulation"?(page==="prediction"?"prediction":"experiment"):view;
    for(const a of nav){
      if(a.hash==="#"+selected)a.setAttribute("aria-current","page");
      else a.removeAttribute("aria-current");
    }
    if(view!=="simulation"){
      views[view].mount(get(view),which.join("/"));
      const h1=get(view).querySelector("h1");
      document.title=h1.textContent+" · "+title;
      if(old)h1.focus({preventScroll:true});
      window.scrollTo(0,0);
    }else{
      document.title=title;
      if(page==="experiment"||page==="prediction")get(page).scrollIntoView();
      else if(old!=="simulation"||page==="top")window.scrollTo(0,0);
    }
  }
  get("back-top").onclick=e=>{
    e.preventDefault();
    window.scrollTo(0,0);
    document.querySelector(".brand").focus({preventScroll:true});
  };
  window.addEventListener("hashchange",route);
  route();
})();
