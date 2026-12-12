/* Home and About only: scroll reveal + active nav link. Pages work without it. */
(function(){
  var d=document,root=d.documentElement;
  var reduce=window.matchMedia&&window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  var nodes=d.querySelectorAll('.stats li,.mcard,.meet,.entry,.agenda,.news li,.edu li,.tools div,.extra li,section.contact,h2');
  if('IntersectionObserver' in window&&!reduce){
    root.classList.add('rv-on');
    var io=new IntersectionObserver(function(es){es.forEach(function(e){if(e.isIntersecting){e.target.classList.add('in');io.unobserve(e.target);}});},{threshold:.12,rootMargin:'0px 0px -6% 0px'});
    nodes.forEach(function(n,i){n.classList.add('rv');n.style.setProperty('--d',((i%3)*90)+'ms');io.observe(n);});
  }
  /* keep the +button outside the clamped summary */
  d.querySelectorAll('.entry').forEach(function(en){
    var sum=en.querySelector('.sum'),b=sum&&sum.querySelector('.more-btn');
    if(!b)return;var row=d.createElement('div');row.className='detail-row';sum.insertAdjacentElement('afterend',row);row.appendChild(b);
    var less=en.querySelector('.less-btn');if(less)row.appendChild(less);
  });
  var links=[].slice.call(d.querySelectorAll('.top a[href^="#"]'));
  var secs=links.map(function(a){return d.querySelector(a.getAttribute('href'));});
  if(links.length&&'IntersectionObserver' in window){
    var so=new IntersectionObserver(function(es){es.forEach(function(e){
      if(e.isIntersecting){var i=secs.indexOf(e.target);links.forEach(function(l,j){l.classList.toggle('on',i===j);});}
    });},{rootMargin:'-40% 0px -55% 0px'});
    secs.forEach(function(s){if(s)so.observe(s);});
  }
})();
/* hero parallax (desktop pointer only) */
(function(){
  var h=document.querySelector('.hero');
  if(!h||!window.matchMedia||!matchMedia('(hover:hover) and (min-width:861px)').matches||matchMedia('(prefers-reduced-motion: reduce)').matches)return;
  h.addEventListener('mousemove',function(e){var r=h.getBoundingClientRect();
    h.style.setProperty('--px',((e.clientX-r.left)/r.width-.5).toFixed(3));h.style.setProperty('--py',((e.clientY-r.top)/r.height-.5).toFixed(3));});
  h.addEventListener('mouseleave',function(){h.style.setProperty('--px',0);h.style.setProperty('--py',0);});
})();
