// SPDX-License-Identifier: BSD-3-Clause
// Copyright 2026 Moffitt Cancer Center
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
  // Timestamps: server time when sent, else this browser's clock (YYYY-MM-DD HH:MM).
  function stamp(m){ if(m && m.time) return m.time; var d=new Date(), p=function(n){ return (n<10?'0':'')+n; };
    return d.getFullYear()+'-'+p(d.getMonth()+1)+'-'+p(d.getDate())+' '+p(d.getHours())+':'+p(d.getMinutes()); }
  Shiny.addCustomMessageHandler('agent_live_reset',function(m){
    var f=feed(); if(!f) return; f.innerHTML=''; f.style.display='block';
    var h=el('div','live-head'); h.appendChild(el('span','live-title','What the agent is doing'));
    h.appendChild(el('span','live-status working',m.status||'Starting')); f.appendChild(h);
    var t=el('div','live-when','Started '+stamp(m)); if(m.time_full) t.title=m.time_full; f.appendChild(t);
    f.appendChild(el('div','live-list'));
  });
  Shiny.addCustomMessageHandler('agent_live_status',function(m){
    var f=feed(); if(!f) return; var s=f.querySelector('.live-status'); if(!s) return;
    s.textContent=m.status; s.className='live-status '+(m.done?(m.failed?'failed':'finished'):'working');
    if(m.done){ var t=f.querySelector('.live-when'); if(t && t.textContent.indexOf('Finished')<0) t.textContent+='  \u00b7  Finished '+stamp(m); }
  });
  Shiny.addCustomMessageHandler('agent_live_step',function(m){
    var f=feed(); if(!f) return; var list=f.querySelector('.live-list'); if(!list) return;
    var it=el('div','live-item '+m.kind);
    var ts=el('div','live-time',stamp(m)); if(m.time_full) ts.title=m.time_full; it.appendChild(ts);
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

// ---- Figure "Explain" pop-out windows: draggable, resizable; the figure is redrawn at the window's size. ----
(function(){
  var z = 3000;
  function front(el){ el.style.zIndex = (++z); }
  function title(btn,id){
    try { var c = $(btn).closest('.panel-card,.card,.panel,.tab-pane');
      var h = c.find('.panel-title,h3,h4,h2').first().text().trim(); if(h) return h; } catch(e){}
    return id;
  }
  window.berlinFigExplain = function(id,btn){
    Shiny.setInputValue('figpop_open',{id:id,title:title(btn,id),nonce:Math.random()},{priority:'event'});
  };
  function sendSize(el,key){
    var f = el.querySelector('.figpop-fig'); if(!f) return;
    Shiny.setInputValue('figpop_size',{key:key,w:Math.max(240,f.clientWidth-6),h:Math.max(180,f.clientHeight-6),nonce:Math.random()},{priority:'event'});
  }
  function layout(el){
    var b = el.querySelector('.figpop-body'); if(!b) return;
    b.classList.toggle('figpop-wide', el.clientWidth > 1.55*el.clientHeight && el.clientWidth > 900);
  }
  function openWindow(el,m){
    var img = el.querySelector('.figpop-fig img'); var txt = el.querySelector('.figpop-txt .shiny-html-output');
    var w = window.open('', 'figpop_win_'+m.key, 'width=1200,height=850,resizable=yes,scrollbars=yes');
    if(!w){ alert('The browser blocked the new window; allow pop-ups for this page.'); return; }
    var esc = function(s){ return String(s).replace(/[&<>]/g,function(c){return {'&':'&amp;','<':'&lt;','>':'&gt;'}[c];}); };
    w.document.open();
    w.document.write('<!doctype html><html><head><meta charset="utf-8"><title>'+esc(m.title)+'</title><style>'+
      'body{font-family:-apple-system,Segoe UI,Helvetica,Arial,sans-serif;margin:0;color:#1f2d33}header{padding:10px 16px;background:#1f3a44;color:#fff;font-weight:600}'+
      '.wrap{display:flex;gap:16px;padding:12px;flex-wrap:wrap}.fig{flex:1 1 640px;min-width:320px}.fig img{width:100%;height:auto;border:1px solid #ddd}'+
      '.txt{flex:1 1 360px;min-width:300px;font-size:14px;line-height:1.45}.muted{color:#6b7b82}table{border-collapse:collapse;font-size:12px}td,th{border:1px solid #ddd;padding:2px 6px}'+
      '</style></head><body><header>'+esc(m.title)+'</header><div class="wrap"><div class="fig">'+(img?'<img src="'+img.src+'">':'')+'</div><div class="txt">'+
      (txt?txt.innerHTML:'')+'</div></div></body></html>');
    w.document.close();
  }
  Shiny.addCustomMessageHandler('figpop_create',function(m){
    var old = document.getElementById('figpop_'+m.key);
    if(old){ front(old); return; }
    var n = document.querySelectorAll('.figpop').length;
    var el = document.createElement('div'); el.className = 'figpop'; el.id = 'figpop_'+m.key;
    el.style.left = (80+24*n)+'px'; el.style.top = (70+24*n)+'px';
    el.innerHTML =
      '<div class="figpop-head"><span class="figpop-title"></span><span class="figpop-btns">'+
      '<a id="figpop_docx_'+m.key+'" class="shiny-download-link figpop-dl" href="" target="_blank" download title="Download the figure and discussion as a Word document">&#8615; Word</a>'+
      '<button type="button" data-act="redo" title="Ask the agent again">&#8635;</button>'+
      '<button type="button" data-act="win" title="Open in a new browser window">&#10697;</button>'+
      '<button type="button" data-act="close" title="Close">&times;</button></span></div>'+
      '<div class="figpop-body"><div class="figpop-fig"><div id="figpop_img_'+m.key+'" class="shiny-image-output"></div>'+
      '<div class="figpop-loading"><div class="figpop-spin"></div><span>Drawing figure\u2026</span></div></div>'+
      '<div class="figpop-txt"><div id="figpop_txt_'+m.key+'" class="shiny-html-output"></div>'+
      '<div class="figpop-ask"><input type="text" placeholder="Ask a follow-up about this figure\u2026"><button type="button">Ask</button></div></div></div>';
    el.querySelector('.figpop-title').textContent = m.title;
    document.body.appendChild(el); front(el); layout(el);
    Shiny.bindAll(el);
    el.addEventListener('mousedown',function(){ front(el); });
    // drag by the header
    var head = el.querySelector('.figpop-head');
    head.addEventListener('mousedown',function(e){
      if(e.target.closest('button,a')) return; e.preventDefault();
      var sx=e.clientX, sy=e.clientY, ox=el.offsetLeft, oy=el.offsetTop;
      // keep the header (and its buttons) on screen
      function mv(ev){ var mx=Math.max(0,window.innerWidth-Math.min(el.offsetWidth,window.innerWidth)), my=Math.max(0,window.innerHeight-40);
        el.style.left=Math.min(mx,Math.max(0,ox+ev.clientX-sx))+'px'; el.style.top=Math.min(my,Math.max(0,oy+ev.clientY-sy))+'px'; }
      function up(){ document.removeEventListener('mousemove',mv); document.removeEventListener('mouseup',up); }
      document.addEventListener('mousemove',mv); document.addEventListener('mouseup',up);
    });
    el.querySelector('[data-act=close]').onclick = function(){ Shiny.unbindAll(el); el.remove(); };
    el.querySelector('[data-act=redo]').onclick = function(){ Shiny.setInputValue('figpop_redo',m.id,{priority:'event'}); };
    el.querySelector('[data-act=win]').onclick = function(){ openWindow(el,m); };
    var inp = el.querySelector('.figpop-ask input');
    function ask(){ var q = inp.value.trim(); if(!q) return; Shiny.setInputValue('figpop_ask',{id:m.id,q:q,nonce:Math.random()},{priority:'event'}); inp.value=''; }
    el.querySelector('.figpop-ask button').onclick = ask;
    inp.addEventListener('keydown',function(e){ if(e.key==='Enter') ask(); });
    // redraw the figure at the window's size (debounced)
    var t = null;
    if(window.ResizeObserver){
      new ResizeObserver(function(){ layout(el); clearTimeout(t); t = setTimeout(function(){ sendSize(el,m.key); },350); }).observe(el);
    }
    setTimeout(function(){ sendSize(el,m.key); },50);
    // "Drawing figure..." overlay while the image is (re)drawn
    var ld = el.querySelector('.figpop-loading'), imgId = 'figpop_img_'+m.key;
    function busy(on){ if(ld) ld.style.display = on ? 'flex' : 'none'; }
    $(document).on('shiny:recalculating.'+m.key, function(e){ if(e.target && e.target.id===imgId) busy(true); });
    $(document).on('shiny:value.'+m.key+' shiny:error.'+m.key, function(e){ if(e.name===imgId || (e.target && e.target.id===imgId)){
      setTimeout(function(){ var im = el.querySelector('#'+imgId+' img'); if(im && !im.complete){ im.onload = im.onerror = function(){ busy(false); }; } else busy(false); },30); } });
    el.querySelector('[data-act=close]').addEventListener('click',function(){ $(document).off('.'+m.key); });
  });
})();

// ---- Long-list picker (ct_picker): filter, select/clear shown, groups, minimum cells, counter ----
(function(){
  function boxes(id){ return $('#'+id+' input[type=checkbox]'); }
  function count(id){ var b = boxes(id); $('.ctp-count[data-for="'+id+'"]').text(b.filter(':checked').length+' of '+b.length+' selected'); }
  function set(id,pred,val){ boxes(id).each(function(){ if(pred(this)) this.checked = val; }); $('#'+id).trigger('change'); count(id); }
  function shown(el){ return $(el).closest('.checkbox').css('display') !== 'none'; }
  $(document).on('input','.ctp-search',function(){
    var id = $(this).data('for'), terms = this.value.toLowerCase().split(',').map(function(t){ return t.trim(); }).filter(Boolean);
    boxes(id).each(function(){ var t = $(this).closest('label').text().toLowerCase();
      $(this).closest('.checkbox').css('display', (!terms.length || terms.some(function(q){ return t.indexOf(q) >= 0; })) ? '' : 'none'); });
  });
  $(document).on('click','.ctp-act',function(e){
    e.preventDefault(); var id = $(this).data('for'), a = $(this).data('act');
    if(a==='sel_shown') set(id,shown,true); else if(a==='clr_shown') set(id,shown,false);
    else if(a==='sel_all') set(id,function(){ return true; },true); else if(a==='clr_all') set(id,function(){ return true; },false);
    else if(a==='min_apply'){ var n = $(this).data('n') || {}, k = parseFloat($('.ctp-min-n[data-for="'+id+'"]').val()) || 0;
      boxes(id).each(function(){ if((n[this.value] || 0) < k) this.checked = false; }); $('#'+id).trigger('change'); count(id); }
  });
  $(document).on('click','.ctp-chip',function(){
    var id = $(this).data('for'), m = $(this).data('members') || [], b = boxes(id).filter(function(){ return m.indexOf(this.value) >= 0; });
    var all = b.length && b.filter(':checked').length === b.length; b.prop('checked', !all); $('#'+id).trigger('change'); count(id);
  });
  $(document).on('change','.ctp input[type=checkbox]',function(){ count($(this).closest('.shiny-input-checkboxgroup').attr('id')); });
  $(document).on('shiny:inputchanged',function(e){ if($('.ctp-count[data-for="'+e.name+'"]').length) setTimeout(function(){ count(e.name); },0); });
})();
