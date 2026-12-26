// Small helpers for every page except the home page. The pages work without them.
(() => {
  const store = {                       // a browser may refuse to remember things
    get(key) { try { return localStorage.getItem(key); } catch { return null; } },
    set(key, value) { try { localStorage.setItem(key, value); } catch { /* fine */ } },
  };

  // Hide or show the code cells, and remember the choice.
  const button = document.getElementById("toggle-code");
  if (button) {
    const show = hidden => {
      document.body.classList.toggle("no-code", hidden);
      button.textContent = hidden ? "Show the code" : "Hide the code";
    };
    show(store.get("course.hideCode") === "1");
    button.hidden = false;
    button.addEventListener("click", () => {
      const hidden = !document.body.classList.contains("no-code");
      show(hidden);
      store.set("course.hideCode", hidden ? "1" : "0");
    });
  }

  // What was read: docs/_template.html (the home page) uses the same three entries.
  const { module, lang } = document.body.dataset;
  const recall = (key, other) => { try { return JSON.parse(store.get(key)) ?? other; } catch { return other; } };
  const remember = at => { if (module) store.set("course.last", JSON.stringify({ id: module, lang, at })); };
  if (module) {
    const was = recall("course.last", {});
    remember(was.id === module && was.lang === lang ? was.at : "");
    store.set("course.lang", JSON.stringify(lang));
    const done = document.getElementById("done");
    const ids = () => { const list = recall("course.read", []); return Array.isArray(list) ? list : []; };
    const show = () => {
      const yes = ids().includes(module);
      done.querySelector("span").textContent = yes ? "You have read this module." : "";
      done.querySelector("button").textContent = yes ? "Mark as not read" : "Mark as read";
    };
    show();
    done.hidden = false;
    done.querySelector("button").addEventListener("click", () => {
      const list = ids();
      store.set("course.read", JSON.stringify(list.includes(module) ? list.filter(i => i !== module) : [...list, module]));
      show();
    });
    addEventListener("storage", show);
  }

  // "On this page": open beside the text on a wide screen, and mark the section in view.
  const toc = document.getElementById("toc");
  if (toc) {
    const wide = matchMedia("(min-width:1420px)");
    const fit = () => { toc.open = wide.matches; };
    fit();
    wide.addEventListener("change", fit);
    const links = [...toc.querySelectorAll("a")];
    const targets = links.map(a => document.getElementById(a.hash.slice(1)));
    let waiting = false, now = -1;
    const mark = () => {
      waiting = false;
      const before = now;
      now = -1;
      targets.forEach((t, i) => { if (t.getBoundingClientRect().top < innerHeight * 0.3) now = i; });
      links.forEach((a, i) => i === now ? a.setAttribute("aria-current", "true") : a.removeAttribute("aria-current"));
      if (now !== before) remember(now < 0 ? "" : targets[now].id);
    };
    addEventListener("scroll", () => { if (!waiting) { waiting = true; requestAnimationFrame(mark); } }, { passive: true });
    toc.addEventListener("click", e => { if (e.target.closest("a") && !wide.matches) toc.open = false; });
  }

  // A formula inside a sentence that is wider than the screen gets its own scroll box.
  window.addEventListener("load", () => {
    const ready = window.MathJax && MathJax.startup && MathJax.startup.promise;
    if (ready) ready.then(() => {
      const room = document.querySelector("main").clientWidth;
      document.querySelectorAll("mjx-container:not([display])").forEach(formula => {
        if (formula.getBoundingClientRect().width > room) formula.classList.add("wide");
      });
    });
  });
})();
