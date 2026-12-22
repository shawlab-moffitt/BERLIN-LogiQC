// "reference" is a section of the Annotation tab.
function berlinGoTab(tab){
  var inner = tab==='reference' ? 'methods' : (tab==='harmonized' ? 'harmonized' : null);
  var a=document.querySelector('#analysis_tab a[data-value="'+(inner ? 'annotation' : tab)+'"]'); if(a) a.click();
  if(inner){ var b=document.querySelector('#ann_section a[data-value="'+inner+'"]'); if(b) b.click(); }
}
// Live agent activity feed and tab switching (messages sent by R/agent_live.R via app.R).
(function(){
  function feed(){ return document.getElementById('agent-live'); }
  function el(tag,cls,text){ var e=document.createElement(tag); if(cls) e.className=cls; if(text!=null) e.textContent=text; return e; }
  var icons={thinking:'\u{1F4AD}',note:'\u{1F4AC}',done:'\u2713',failed:'\u2715',waiting:'\u2026'};
  Shiny.addCustomMessageHandler('agent_live_reset',function(m){
    var f=feed(); if(!f) return; f.innerHTML=''; f.style.display='block';
    var h=el('div','live-head'); h.appendChild(el('span','live-title','What the agent is doing'));
    h.appendChild(el('span','live-status working',m.status||'Starting')); f.appendChild(h);
    f.appendChild(el('div','live-list'));
  });
  Shiny.addCustomMessageHandler('agent_live_status',function(m){
    var f=feed(); if(!f) return; var s=f.querySelector('.live-status'); if(!s) return;
    s.textContent=m.status; s.className='live-status '+(m.done?(m.failed?'failed':'finished'):'working');
  });
  Shiny.addCustomMessageHandler('agent_live_step',function(m){
    var f=feed(); if(!f) return; var list=f.querySelector('.live-list'); if(!list) return;
    var it=el('div','live-item '+m.kind);
    var row=el('div','live-row'); row.appendChild(el('span','live-icon',icons[m.kind]||'•'));
    row.appendChild(el('span','live-text',m.title)); it.appendChild(row);
    if(m.detail) it.appendChild(el('div','live-detail',m.detail));
    if(m.img){ var im=el('img','live-img'); im.src=m.img; im.alt=m.title; im.title='Click to enlarge';
      im.onclick=function(){ im.classList.toggle('big'); }; it.appendChild(im); }
    if(m.tab){ var go=el('a','live-go','Open '+m.tab+' tab →'); go.href='#';
      go.onclick=function(e){ e.preventDefault(); berlinGoTab(m.tab); };
      it.appendChild(go); }
    list.appendChild(it); it.scrollIntoView({block:'nearest',behavior:'smooth'});
  });
  Shiny.addCustomMessageHandler('agent_switch_tab',function(m){
    berlinGoTab(m.tab);
  });
})();

// Tables drawn while their tab was hidden measure column widths as zero, so headers drift from the cells.
// Re-measure visible tables whenever a tab, collapsible panel or the window changes.
(function(){
  function adjust(){ if(window.jQuery && $.fn.dataTable){ try { $.fn.dataTable.tables({visible:true,api:true}).columns.adjust(); } catch(e){} } }
  $(document).on('shown.bs.tab shown.bs.collapse', function(){ setTimeout(adjust,30); });
  $(window).on('resize', function(){ setTimeout(adjust,100); });
  $(document).on('shiny:value', function(){ setTimeout(adjust,150); });
})();
