const $ = id => document.getElementById(id)
const art = id => $(id).innerHTML
const two = n => String(n).padStart(2,'0')
const anchor = (id,label,cls='')=>`<a class="${cls}" href="#${id}">${label}</a>`
const external = (url,label,cls='')=>`<a class="${cls}" href="${url}" rel="noopener noreferrer" target="_blank">${label}&nbsp;<span aria-hidden="true">↗</span></a>`
const prose = (s,cls='') => `<p class="${cls}">${s}</p>`
const head = s => `<h2>${s}</h2>`
const power = s => s.replace(/\^(-?\d+)/g,'<sup>$1</sup>')
const group = (left,right) => `<div class="columns"><figure>${left}</figure><div class="copy">${right}</div></div>`
const labels = (...items)=>`<div class="labels">${items.map(([a,b])=>`<div>${a}<small>${b}</small></div>`).join('')}</div>`
const keyline = bits=>`<div class="math">${bits.map(s=>`<span>${power(s)}</span>`).join('')}</div>`
const select = (id,idx,list) => `<div class="switches">${list.map((item,i)=>`<button type="button" aria-pressed="${i===idx}" data-${id}="${i}">${item}</button>`).join('')}</div>`
const go = (n,arrow='') => anchor(n,`<i>${two(n)}</i> ${section(n)} ${arrow}`)
const pageNumber = () => /^#[1-8]$/.test(location.hash)? Number(location.hash.slice(1)):1
let page=pageNumber()
let click=5,ring=46,sign=0

function section(n){
  if(n===1) return 'Cover'
  if(n===8) return d.nav
  return d.sections[n-1].toLowerCase().replace(/^./,s=>s.toUpperCase())
}
function start(){
  return `<div class="opening">
    <div class="preface">
      <div class="kicker">An illustrated guide to five papers</div>
      <h1>${d.cover[0]}<br><em>${d.cover[1]}</em></h1>
      <p>${d.sub}</p>
      ${anchor(2,'Start with five clicks <b>→</b>','begin')}
    </div>
    <a href="#2" class="seal" aria-label="${d.titles[1]}">${art('seal')}</a></div>`
}
function clicks(){
  const values=['Start',...data.events.map(([,s])=> (s===1?'+1':'−1'))]
  const controls=`<div class="record">${art('motor')}<div><h3>${d.traceNote}</h3>
    <div class="record-trace">${art('trace')}</div>
    <small>Choose a click to see the count</small></div></div>
    <div id="stairs"></div>${select('step',click,values)}
    <p id="state" class="readout" aria-live="polite"></p>`
  return group(controls,head(d.clickTitle)+prose(d.clickBody)+prose(d.reset)+head(d.statsTitle)+prose(d.stats)+keyline(['F = C₂','S = C₃','K = C₄ / C₂']))
}
function countChart(){
  const X=t=>32+49*t, Y=c=>153-42*c
  let points='M'+X(0)+' '+Y(0),count=0,best=0,last=0,dots='',marked=[]
  const events=[[0,0],...data.events]
  let grid=[0,1,2,3].map(i=>`<line x1="32" x2="473" y1="${Y(i)}" y2="${Y(i)}" class="grid"/><text x="11" y="${Y(i)+5}">${i}</text>`).join('')
  let all=points,phrase=''
  events.forEach(([t,s],i)=>{
    count+=s
    all+=`H${X(t)}V${Y(count)}`
    if(i>click)return
    points=all
    const fresh=count>best
    const waiting=t-last
    if(fresh){best=count;last=t;marked.push(t)}
    if(i===click){
      let until=t===8?9:t
      points+=`H${X(until)}`
      phrase='Time '+t+' · '+d.count+' '+count+' · '
      phrase+=i===0?'Detector on':
        i===1?'First high. Start timing.':
        fresh?`New high after ${waiting} time units`:
        s<0?'Backward. Keep waiting.':
        'Back to 1. Keep waiting.'
    }
    dots+=`<circle cx="${X(t)}" cy="${Y(count)}" r="${i===click?6.2:4.3}" class="${fresh?'high':'low'}"/>`
  })
  grid+=Array.from({length:10},(_,i)=>`<text x="${X(i)}" y="180" class="${events[click][0]===i?'active':''}">${i}</text>`).join('')
  let intervals=''
  for(let i=1;i<marked.length;i++){
    const a=X(marked[i-1]), b=X(marked[i])
    intervals += `<path class="wait" d="M${a} 1v-8H${b}v8"/><text class="active" x="${(a+b)/2}" y="-15">${i===1?d.first:d.second}</text>`
  }
  grid+=`<text style="text-anchor:start" x="3" y="-5">${d.count}</text><text style="text-anchor:end" x="475" y="139">${d.axis}</text>`
  $('stairs').innerHTML=`<svg class="chart" viewBox="0 -34 495 226" aria-hidden="true">${grid}${intervals}<path class="future" d="${all}H${X(9)}"/><path class="series" d="${points}"/>${dots}</svg>`
  $('state').textContent=phrase
  document.querySelectorAll('[data-step]').forEach((b,i)=>{
    b.setAttribute('aria-pressed',i===click)
    b.setAttribute('aria-label',i===0?b.textContent:`Time ${events[i][0]}, click ${i}, `+b.textContent)
  })
}
function cost(){
  const controls=`<div id="ringplot"></div>
    <p class="readout" aria-live="polite" id="sum"></p>
    <div class="range"><label for="sites">${d.graphX}</label>
      <input type="range" min="42" max="58" step="1" value="${ring}" id="sites"><output id="ringvalue" for="sites"></output></div>
    <div class="switches jump"><button data-ring="42">42 · ${d.sizeA}</button><button data-ring="46">46 · ${d.sizeB}</button></div>`
  return group(controls,head(d.sizeHeading)+prose(d.sizeText)+keyline(['F = 1/4','S = 1/100','K = −3/20'])+prose(d.freedom+' · '+d.composition,'note')+prose('Move the slider to see how extra ring sites can save leaves.','try'))
}
function drawRing(){
  const total=data.costs[ring],leaves=total-ring
  let inside='<circle cx="115" cy="115" r="81" class="orbit"/>'
  let attached=new Set(Array.from({length:leaves},(_,i)=>Math.floor(i*ring/leaves)))
  for(let i=0;i<ring;i++){
    let t=2*Math.PI*i/ring
    const a=115+81*Math.sin(t),b=115-81*Math.cos(t)
    const x=115+105*Math.sin(t),y=115-105*Math.cos(t)
    if(attached.has(i))inside+=`<path stroke="var(--brass)" d="M${a} ${b}L${x} ${y}"/><circle class="branch" cx="${x}" cy="${y}" r="3.9"/>`
    inside+=`<circle class="site" cx="${a}" cy="${b}" r="3"/>`
  }
  inside+=`<text x="115" y="124" class="total">${total}</text><text x="115" y="153">${d.stateUnit}</text>`
  const X=t=>279+13*(t-42),Y=n=>180-(n-58)*9.1
  let graph=[58,62,66,70].map(n=>`<text x="254" y="${Y(n)+5}">${n}</text><path d="M279 ${Y(n)}H487" class="grid"/>`).join('')
  graph+=[42,46,50,54,58].map(n=>`<text x="${X(n)}" y="204">${n}</text>`).join('')
  graph+=`<text x="380" y="34">${d.graphY}</text><text x="380" y="229">${d.graphX}</text>`
  const points=Object.entries(data.costs)
  graph+=`<path class="series" d="M${points.map(([n,v])=>`${X(n)} ${Y(v)}`).join('L')}"/>`
  graph+=points.map(([n,v])=>`<circle class="site" cx="${X(n)}" cy="${Y(v)}" r="3.25"/>`).join('')
  graph+=`<circle class="high" cx="${X(ring)}" cy="${Y(total)}" r="7"/>`
  $('ringplot').innerHTML=`<svg class="chart" aria-hidden="true" viewBox="-5 -6 508 250">${inside+graph}</svg>`
  $('sum').textContent=`${ring} ring sites + ${leaves} leaves = ${total} states`
  $('ringvalue').textContent=ring
  $('sites').value=ring
  document.querySelectorAll('[data-ring]').forEach(b=>b.setAttribute('aria-pressed',Number(b.dataset.ring)===ring))
}

function twins(){
  const visual=art('pair')+labels([d.topologyA,d.six],[d.topologyB,d.seven])+prose(d.common,'note centered')
  const controls=`<div class="condition"><h3>Previous click</h3>${select('sign',sign,['+ Forward','− Backward'])}</div><div id="probabilities" aria-live="polite"></div>`
  return group(visual,head(d.sameSign)+controls+prose(d.law)+prose(d.costLaw))
}
function probabilities(){
  $('probabilities').innerHTML=data.prob[sign].map(([n,b],i)=>{
    let label=i===0?'Next forward':'Next backward'
    return `<div><small>${label}</small><div><strong>${(n/b*100).toFixed(2)}%</strong><small>${n} / ${b}</small></div></div>`
  }).join('')
  document.querySelectorAll('[data-sign]').forEach((el,i)=>el.setAttribute('aria-pressed',sign===i))
}
function cap(){
  return group(keyline(['Q = 1/9 − 10^-8','F = 3','S = 49/4','K = 100'])+art('speed')+labels([d.capA,d.five],[d.capB,d.seven])+prose(d.ringCaption,'note centered'),
      prose(d.capText)+head(d.capHeading)+prose(d.capNext)+prose(d.drive,'note gloss'))
}
function rare(){
  let marks=`<path class="series" d="M22 132H532"/>`
  for(let e=0;e<22;e++){
    let x=22+510*e/21
    marks+=`<path stroke="var(--blue)" d="M${x} 132v${e%3?5:10}"/>`
    if(e%3===0)marks+=`<text x="${x}" y="168">${e?`10<tspan dy="-7" font-size="12">${e}</tspan>`:'1'}</text>`
  }
  data.scale.forEach((v,i)=>{
    let x=22+510*Math.log10(v)/21,u=[89,276,462][i],col=['var(--brass)','var(--red)','var(--blue)'][i]
    const s=d.magnitudes[i].split('^')
    const mark=[`<path class="tick" d="M${x} 123l9 9-9 9-9-9z"/>`,`<circle class="tick" cx="${x}" cy="132" r="7"/>`,`<rect class="tick" x="${x-6}" y="126" width="12" height="12"/>`][i]
    marks+=`<g style="color:${col}"><text x="${u}" y="29" class="maglabel">${d.times[i]}</text><text x="${u}" y="69" class="mag">${s[0]}${s[1]?`<tspan dy="-11" font-size="18">${s[1]}</tspan>`:''}</text>
      <path class="pointer" stroke="currentColor" stroke-width="1.2" d="M${u} 83v8L${x} 114V132"/>${mark}</g>`
  })
  const plot=`<div class="scale"><h3>${d.logLabel}</h3><small>${d.logNote}</small></div><svg class="chart" viewBox="0 0 556 180" role="img" aria-label="${d.times.map((l,i)=>l+' '+d.magnitudes[i]).join(', ')}">${marks}</svg>`
  const smallPlot=`<div class="ticks"><small>${d.logNote}</small>
     ${d.times.map((s,i)=>`<div class="scale-item"><strong><i aria-hidden="true"></i>${s}</strong><span>${power(d.magnitudes[i])}</span></div>`).join('')}
     <svg class="chart" viewBox="0 111 556 71" aria-hidden="true">${marks}</svg></div>`
  return group('<div class="longscale">'+plot+'</div>'+smallPlot+`<div class="verdict"><span>${d.odds[0]}</span><em>${d.odds[1]}</em><small>${d.oddsTail}</small></div>`,
      head(d.entryHead)+prose(d.entryText)+prose(d.weight))
}
function duration(){
  const rates=`<div class="powers">${[2,4].map((k,i)=>`<div><strong>T<sup>${k}</sup></strong><div>${d.cases[i].replace('six-state','<span class="keep">six-state</span>')}</div><small>${d.caseText[i]}</small></div>`).join('')}</div>`
  const table=`<table><thead><tr>${d.rowHeads.map(h=>`<th scope="col">${h}</th>`).join('')}</tr></thead><tbody>${d.rows.map(row=>`<tr>${row.map(c=>`<td>${c}</td>`).join('')}</tr>`).join('')}</tbody></table>`
  return group(rates+prose(d.asym)+prose(d.threshold,'note gloss'),head(d.window)+keyline(['T = 10^17',d.duration+' = 10^43'])+table+prose(d.risk))
}
function directory(){
  const {repo,tag,papers,download}=data.links
  const groups=[[0,1,2],[3],[4]]
  const items=groups.map((ids,i)=>{
    const topic=tag+'reading/'+['size','topology','time'][i]+'.md'
    const top=`<div class="topic"><h3>${d.mapLabels[i]}</h3>${external(topic,d.mapLink)}</div>`
    return top+ids.map(id=>`
      <div class="paper">
        <i>${two(id+1)}</i>
        <div>${external(tag+papers[id],d.papers[id])}<small>${d.desc[id]}</small></div>
        <span>${d.pages[id]}</span>
      </div>`).join('')
  }).join('')
  const links=external(tag+'fixed/REVIEW.md',d.audit)+external(repo,d.mapRepo)
  const downloads=`<div class="downloads">
    <h3>Take a copy</h3>
    ${external(download+'guide.pdf','Illustrated guide · PDF')}
    ${external(download+'guide.html','Offline reader · HTML')}
    ${external(download+'cycle-current-synthesis.zip','Papers, figures and code · ZIP')}
  </div>`
  const credits=`<aside>
    ${prose(d.ending)}${links}${downloads}
    ${prose('Open the HTML file in a browser to use the experiments offline. Paper, code and download links open on GitHub.','note')}
    ${prose(d.terms,'note')}<button type="button" id="licenses">Type and licenses</button>
  </aside>`
  return `<div class="directory"><div>${items}</div>${credits}</div>`
}
function draw(){
  document.body.className=page===1?'cover':'page p'+page
  document.title=(page===1?'':d.titles[page-1]+' · ')+d.title
  $('brand').textContent=d.head
  $('selection').innerHTML=d.titles.map((title,i)=>`<option value="${i+1}" ${page===i+1?'selected':''}>${two(i+1)} ${section(i+1)}</option>`).join('')
  let top=page===1?'':`<div class="lead">
    <div class="section-line"><span class="kicker">${two(page)} ${d.sections[page-1]}</span>${page>2?anchor(2,art('trace')+d.guideKey,'key'):''}</div>
    <h1>${d.titles[page-1]}</h1><p>${page===8?d.mapIntro:d['intro'+page]}</p></div>`
  $('main').innerHTML=top+[start,clicks,cost,twins,cap,rare,duration,directory][page-1]()
  const links=data.links
  if(page===1){
    $('foot').innerHTML=[3,4,7].map((n,i)=>anchor(n,`<i>${two(n)}</i><span>${d.links[i]}</span><b>→</b>`)).join('')
  }else{
    $('foot').innerHTML=go(page-1)+
      (page<8?external(links.tag+links.papers[links.sources[page]],d.sources[page-1],'source'):'')+
      (page<8?go(page+1,'→'):go(1,'→'))
  }
  if(page===2)countChart()
  if(page===3)drawRing()
  if(page===4)probabilities()
}
function turn(){
  page=pageNumber()
  draw()
  $('main').focus({preventScroll:true})
  window.scrollTo({top:0,left:0,behavior:'instant'})
}
$('selection').addEventListener('change',e=>location.hash=e.target.value)
$('main').addEventListener('input',e=>{
  if(e.target.id==='sites'){ring=Number(e.target.value);drawRing()}
})
$('main').addEventListener('click',e=>{
  const b=e.target.closest('button')
  if(!b)return
  if(b.id==='licenses')$('credits').showModal()
  if(b.dataset.step!==undefined){click=Number(b.dataset.step);countChart()}
  if(b.dataset.ring!==undefined){ring=Number(b.dataset.ring);drawRing()}
  if(b.dataset.sign!==undefined){sign=Number(b.dataset.sign);probabilities()}
})
document.addEventListener('keydown',e=>{
  if(e.altKey||e.ctrlKey||e.metaKey||e.shiftKey||$('credits').open||/INPUT|SELECT|TEXTAREA/.test(e.target.tagName))return
  if(e.defaultPrevented)return
  if(e.key==='ArrowRight'&&page<8)location.hash=page+1
  if(e.key==='ArrowLeft'&&page>1)location.hash=page-1
})
window.addEventListener('hashchange',turn)
draw()
