// Behaviour of the site. Every part works without this file except the theme switch, copying,
// the crate descriptions and the moving picture.
(function () {
  "use strict";
  var root = document.documentElement;
  var $ = function (s, e) { return (e || document).querySelector(s); };
  var $$ = function (s, e) { return Array.prototype.slice.call((e || document).querySelectorAll(s)); };

  // Theme: the stored choice wins, otherwise the system setting (first set in the head).
  var system = matchMedia("(prefers-color-scheme: dark)");
  function stored() { try { return localStorage.getItem("theme"); } catch (e) { return null; } }
  function label() {
    var b = $(".theme");
    if (b) b.setAttribute("aria-label", root.dataset.theme === "dark" ? "Use the light theme" : "Use the dark theme");
  }
  system.addEventListener("change", function (e) {
    if (!stored()) { root.dataset.theme = e.matches ? "dark" : "light"; label(); }
  });
  $$(".theme").forEach(function (b) {
    b.addEventListener("click", function () {
      root.dataset.theme = root.dataset.theme === "dark" ? "light" : "dark";
      try { localStorage.setItem("theme", root.dataset.theme); } catch (e) { /* private mode */ }
      label();
    });
  });
  label();

  // Header and menu
  var top = $(".top"), nav = $(".nav"), menu = $(".menu");
  if (top) {
    var stick = function () { top.classList.toggle("stuck", scrollY > 8 && !nav.classList.contains("open")); };
    addEventListener("scroll", stick, { passive: true });
    var setMenu = function (open) {
      nav.classList.toggle("open", open);
      menu.setAttribute("aria-expanded", String(open));
      menu.setAttribute("aria-label", open ? "Close the menu" : "Open the menu");
      stick();
    };
    menu.addEventListener("click", function () { setMenu(!nav.classList.contains("open")); });
    nav.addEventListener("click", function (e) { if (e.target.closest("a")) setMenu(false); });
    addEventListener("keydown", function (e) {
      if (e.key === "Escape" && nav.classList.contains("open")) { setMenu(false); menu.focus(); }
    });
    stick();
  }

  // Copy buttons
  $$(".copy").forEach(function (b) {
    b.addEventListener("click", function () {
      var text = $("pre", b.parentNode).textContent.trim();
      var say = function (ok) {
        b.classList.toggle("done", ok);
        $("#live").textContent = ok ? "Copied" : "Copying failed. Select the text instead.";
        setTimeout(function () { b.classList.remove("done"); $("#live").textContent = ""; }, 1800);
      };
      if (!navigator.clipboard) { say(false); return; }
      navigator.clipboard.writeText(text).then(function () { say(true); }, function () { say(false); });
    });
  });

  // Reveal on scroll, and the current section in the menu
  var seen = $$(".reveal");
  if ("IntersectionObserver" in window) {
    var io = new IntersectionObserver(function (es) {
      es.forEach(function (e) { if (e.isIntersecting) { e.target.classList.add("in-view"); io.unobserve(e.target); } });
    }, { rootMargin: "0px 0px -6% 0px" });
    seen.forEach(function (e) { io.observe(e); });
    var links = $$('.nav a[href^="#"]');
    var spy = new IntersectionObserver(function (es) {
      es.forEach(function (e) {
        if (!e.isIntersecting) return;
        links.forEach(function (a) {
          if (a.getAttribute("href") === "#" + e.target.id) a.setAttribute("aria-current", "true");
          else a.removeAttribute("aria-current");
        });
      });
    }, { rootMargin: "-45% 0px -50% 0px" });
    $$("main section[id]").forEach(function (s) { spy.observe(s); });
  } else {
    seen.forEach(function (e) { e.classList.add("in-view"); });
  }

  // Crates of the architecture diagram
  var detail = $("#crate");
  $$("button.chip").forEach(function (b) {
    b.addEventListener("click", function () {
      $$("button.chip").forEach(function (o) { o.setAttribute("aria-pressed", String(o === b)); });
      $("h3", detail).textContent = "mrs-" + b.textContent.trim();
      $("p", detail).textContent = b.dataset.d;
    });
  });

  // Names and numbers of chart marks on hover
  var tip = $(".tip");
  $$("[data-tip]").forEach(function (m) {
    m.addEventListener("pointermove", function (e) {
      tip.textContent = m.dataset.tip;
      tip.style.left = Math.max(8, Math.min(e.clientX + 14, innerWidth - tip.offsetWidth - 8)) + "px";
      tip.style.top = Math.max(8, e.clientY - 44) + "px";
      tip.classList.add("on");
    });
    m.addEventListener("pointerleave", function () { tip.classList.remove("on"); });
  });

  // The plate: 50 states of examples/moving_source.i in one picture, 10 across and 5 down.
  // Highest temperature in K of each state, from the CSV file of the same run.
  var tmax = [362.6, 400.4, 423.9, 437.5, 445.0, 448.4, 450.8, 452.0, 452.4, 453.5, 453.4, 453.5, 452.9, 453.2, 452.9, 453.7, 453.9, 453.2, 453.9, 453.5, 453.5, 453.6, 453.3, 453.6, 453.7, 453.7, 453.5, 454.1, 453.7, 453.8, 454.1, 453.9, 453.7, 454.0, 454.7, 454.5, 454.7, 454.2, 454.8, 455.1, 456.4, 457.3, 458.0, 459.5, 460.4, 461.9, 464.1, 465.7, 467.4, 470.1];
  var plate = $(".plate"), play = $(".play"), n = tmax.length - 1, timer = 0, visible = true;
  if (plate) {
    var draw = function () {
      plate.style.backgroundPosition = (n % 10) * 100 / 9 + "% " + Math.floor(n / 10) * 25 + "%";
      $("#t").textContent = ((n + 1) * 0.4).toFixed(1) + " s";
      $("#tm").textContent = tmax[n].toFixed(0) + " K";
    };
    var on = function () { return play.getAttribute("aria-pressed") === "true"; };
    var run = function () {
      clearInterval(timer);
      if (on() && visible) timer = setInterval(function () { n = (n + 1) % tmax.length; draw(); }, 110);
    };
    play.addEventListener("click", function () { play.setAttribute("aria-pressed", String(!on())); run(); });
    if (!matchMedia("(prefers-reduced-motion: reduce)").matches) play.setAttribute("aria-pressed", "true");
    if ("IntersectionObserver" in window) {
      new IntersectionObserver(function (es) { visible = es[0].isIntersecting; run(); }).observe(plate);
    }
    draw();
    run();
  }
})();
