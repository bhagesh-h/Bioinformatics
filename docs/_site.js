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
