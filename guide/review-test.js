/* Offline tests for the publication links, Lean reader and reviewer controls. */
"use strict";
const assert=require("node:assert/strict");
const fs=require("node:fs");
const path=require("node:path");
const crypto=require("node:crypto");
const {reviewMarkdown,localNotes,emailDraft}=require("./letter");
require("./sources");
require("./proof");
require("./review");
const read=file=>fs.readFileSync(path.join(__dirname,"..",file),"utf8");
const sha=s=>crypto.createHash("sha256").update(s).digest("hex");
const {steps,evidence}=ProofGuide;
const {contents,region,locate,topics}=LeanReview;
const docs={};
let declared=0,passages=0;
assert.equal(Object.keys(LeanSources).length,13);
for(const [file,source] of Object.entries(LeanSources)){
  assert.equal(sha(read(source.path)),source.sha256);
  assert.equal(region(locate(file),"file").text,read(source.path));
  const {declarations,lines}=contents(file);
  assert.equal(new Set(declarations.map(d=>d.symbol)).size,declarations.length,file);
  for(const d of declarations){
    const t=locate(file+"."+d.symbol);
    assert.deepEqual(t.decl,d);
    assert.equal(locate(file+".L"+(d.start+1)).line,d.start);
    const decl=region(t,"proof").text;
    assert.equal(decl,lines.slice(d.start,d.end+1).join("\n"));
    if(d.kind==="theorem" || d.kind==="lemma"){
      const statement=region(t,"statement").text;
      assert.ok(statement.length<decl.length && decl.startsWith(statement),t.id);
      assert.doesNotMatch(statement,/:=\s*by\b/);
    }
    declared++;
  }
}
assert.equal(locate("Flow.L0"),null);
assert.equal(locate("Flow.L10000000"),null);
assert.equal(locate("__proto__"),null);
assert.equal(locate("Flow.noSuchClaim"),null);
for(const t of topics)assert.ok(locate(t.id),t.id);
for(const [doc,tex,count,math] of [["letter","article",75,166],["appendix","appendix",39,426]]){
  const html=read(doc+".html"),source=read("paper/"+tex+".tex");
  const rows=JSON.parse(html.match(/<script id="commentary" type="application\/json">(.*?)<\/script>/s)[1]);
  const edition=html.match(/data-edition="([0-9a-f]{64})"/)[1];
  assert.equal(edition,sha(source));
  assert.equal(rows.length,count);
  assert.equal(html.match(/<math display=/g).length,math);
  assert.doesNotMatch(html,/<merror|ZZZUNIT|class="math |tide-gravity\.note/);
  const lines=source.split("\n");
  for(const r of rows){
    passages++;
    assert.ok(html.includes('id="'+r.id+'"'),r.id);
    assert.equal(lines.slice(r.lines[0]-1,r.lines[1]).join("\n").trim(),r.src);
    assert.ok(steps[r.appendix-1],r.id);
    if(r.lean)assert.ok(locate(r.lean),r.lean);
    if(r.paper)assert.ok(docs.letter.has(r.paper),r.paper);
    if(r.id==="s"+r.appendix)assert.equal(steps[r.appendix-1].pdfPage,r.page);
    assert.ok(html.includes('id="'+r.id+'" data-page="'+r.page+'"'));
  }
  for(const m of html.matchAll(/href="index.html#review\/([^"]+)"/g))
    assert.ok(m[1]==="reproduce"||locate(m[1]),m[1]);
  docs[doc]=new Set(rows.map(r=>r.id));
  const storage=new Map();
  const adapter={setItem:(k,v)=>storage.set(k,v),getItem:k=>storage.get(k),removeItem:k=>storage.delete(k)};
  const notes=localNotes(adapter,edition,rows);
  const first=rows[0],value="PRIVATE\n~~~\n* review <tag> & Λ";
  notes.put(first.id,value);
  assert.equal(localNotes(adapter,edition,rows).get(first.id),value);
  assert.equal(localNotes(adapter,edition+"2",rows).get(first.id),"");
  const md=reviewMarkdown("Title",edition,rows,notes.get);
  assert.ok(md.includes(value)&&md.includes("~~~~")&&md.includes(doc+".html#"+first.id));
  assert.ok(md.includes("paper/"+tex+".tex")&&!md.includes(rows[1].src));
  assert.ok(md.includes("I-Love-Q-Universality.pdf#page="+first.page));
  const draft=emailDraft("jan.vorel@evolvion.com","Title",first,"Question & α + β?");
  const mail=new URL(draft.url);
  assert.equal(mail.protocol,"mailto:");
  assert.equal(mail.pathname,"jan.vorel@evolvion.com");
  assert.ok(mail.searchParams.get("body").includes("Question & α + β?"));
  assert.ok(draft.plain.includes(doc+".html#"+first.id));
  assert.doesNotMatch(draft.plain,/PRIVATE|file:\/\/|\/Users\//);
  notes.put(first.id,"");
  assert.equal(storage.size,0);
  const transient=localNotes(null,edition,rows);
  transient.put(first.id,value);
  assert.equal(transient.get(first.id),value);
  assert.equal(transient.available(first.id),false);
}
assert.equal(steps.length,11);
steps.forEach((s,i)=>{
  assert.ok(docs.letter.has(s.paper),s.paper);
  assert.ok(docs.appendix.has("s"+(i+1)));
  if(s.lean)assert.ok(locate(s.lean),s.lean);
});
for(const [file] of Object.values(evidence))assert.ok(fs.statSync(path.join(__dirname,"..",file)).isFile());
console.log(`PASS. ${passages} passages, ${steps.length} proof steps, ${topics.length} Lean topics, ${declared} declaration links, notes and draft isolation.`);
