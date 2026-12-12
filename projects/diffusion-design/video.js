(function(){
var nav=document.querySelector(".navr"),th=document.getElementById("theme");
if(!nav||!th)return;
var b=document.createElement("button");b.type="button";b.className="vidbtn";b.setAttribute("aria-label","Watch the project video");
b.innerHTML='Video <svg viewBox="0 0 24 24" width="16" height="16" aria-hidden="true"><path d="M8 5.5v13l11-6.5z" fill="currentColor"/></svg>';
nav.insertBefore(b,th);
var w=document.createElement("div");w.className="vidwin";w.setAttribute("role","dialog");w.setAttribute("aria-label","Project video");
w.innerHTML='<div class="vidbar"><span>AAI 6600 project video</span><button type="button" data-a="fs" aria-label="Full screen"><svg viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round"><path d="M4 9V4h5M20 9V4h-5M4 15v5h5M20 15v5h-5"/></svg></button><button type="button" data-a="x" aria-label="Close video"><svg viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="currentColor" stroke-width="2.2" stroke-linecap="round"><path d="M6 6l12 12M18 6L6 18"/></svg></button></div><video controls playsinline preload="none" poster="course-6600/video/poster.jpg"></video>';
document.body.appendChild(w);
var v=w.querySelector("video");
function open(){if(!v.getAttribute("src"))v.src="course-6600/video/presentation.mp4";w.classList.add("open");v.play().catch(function(){});}
function close(){v.pause();w.classList.remove("open");if(document.fullscreenElement)document.exitFullscreen();}
b.addEventListener("click",function(){w.classList.contains("open")?close():open();});
w.addEventListener("click",function(e){var a=e.target.closest("button[data-a]");if(!a)return;
if(a.dataset.a==="x")close();else{if(document.fullscreenElement)document.exitFullscreen();else if(w.requestFullscreen)w.requestFullscreen();else if(v.webkitEnterFullscreen)v.webkitEnterFullscreen();}});
document.addEventListener("keydown",function(e){if(e.key==="Escape"&&w.classList.contains("open")&&!document.fullscreenElement)close();});
})();
