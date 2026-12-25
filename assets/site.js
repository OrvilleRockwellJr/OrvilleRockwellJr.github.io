/* Home, About and Projects list. Everything on the pages works without this file. */
(function(){
  var d=document,root=d.documentElement,calm=matchMedia('(prefers-reduced-motion: reduce)').matches,io='IntersectionObserver' in window;
  root.classList.add('js');
  /* drawings: hold, then play once in view */
  if(io&&!calm){
    var seen=new IntersectionObserver(function(es){es.forEach(function(e){if(e.isIntersecting){e.target.classList.remove('wait');seen.unobserve(e.target);}});},{threshold:.35});
    d.querySelectorAll('.art').forEach(function(a){a.classList.add('wait');seen.observe(a);});
  }
  /* nav: mark the section on screen */
  var links=[].slice.call(d.querySelectorAll('.top a[href^="#"]')),secs=links.map(function(a){return d.querySelector(a.getAttribute('href'));});
  if(links.length&&io){
    var now=new IntersectionObserver(function(es){es.forEach(function(e){var l=links[secs.indexOf(e.target)];if(l)l.classList.toggle('on',e.isIntersecting);});},{rootMargin:'-45% 0px -54% 0px'});
    secs.forEach(function(s){if(s)now.observe(s);});
  }
  /* hero: slight parallax with a mouse */
  var h=d.querySelector('.hero');
  if(h&&!calm&&matchMedia('(hover:hover) and (min-width:861px)').matches){
    h.addEventListener('mousemove',function(e){var r=h.getBoundingClientRect();
      h.style.setProperty('--px',((e.clientX-r.left)/r.width-.5).toFixed(3));h.style.setProperty('--py',((e.clientY-r.top)/r.height-.5).toFixed(3));});
    h.addEventListener('mouseleave',function(){h.style.setProperty('--px',0);h.style.setProperty('--py',0);});
  }
})();
