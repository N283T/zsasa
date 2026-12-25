// synced from zbiokit-projects@d470f7d by brand/site/sync.py; do not edit here
// ZBioKit site shell: theme toggle (fires "themechange"), tabs, copy buttons, picture zoom, docs
// menu and table of contents.
// Source of truth: zbiokit-projects/brand/site/zbiokit.js. Do not edit the copy in a tool's
// repository; change it here and run brand/site/sync.py. The tool's own scripts go in site.js.
(() => {
  const root = document.documentElement;

  // Theme toggle. The initial theme is applied by an inline script in <head>.
  document.querySelector("[data-theme-toggle]")?.addEventListener("click", () => {
    const current = root.dataset.theme || "dark";
    const next = current === "dark" ? "light" : "dark";
    root.dataset.theme = next;
    try {
      localStorage.setItem("zbiokit-theme", next);
    } catch {}
    // Pictures drawn in a canvas listen for this to redraw in the new colours.
    window.dispatchEvent(new CustomEvent("themechange", { detail: { theme: next } }));
  });

  // Tabs.
  for (const el of document.querySelectorAll("[data-tabs]")) {
    const tabs = [...el.querySelectorAll(":scope > .tabs__list > [role=tab]")];
    const panels = [...el.querySelectorAll(":scope > .tabs__panel")];
    const select = (i, focus) => {
      tabs.forEach((t, k) => {
        t.setAttribute("aria-selected", String(k === i));
        t.tabIndex = k === i ? 0 : -1;
      });
      panels.forEach((p, k) => (p.hidden = k !== i));
      if (focus) tabs[i].focus();
    };
    tabs.forEach((t, i) => {
      t.addEventListener("click", () => select(i));
      t.addEventListener("keydown", (e) => {
        if (e.key === "ArrowRight") select((i + 1) % tabs.length, true);
        if (e.key === "ArrowLeft") select((i - 1 + tabs.length) % tabs.length, true);
      });
    });
  }

  // Copy buttons.
  for (const btn of document.querySelectorAll("[data-copy]")) {
    btn.addEventListener("click", async () => {
      const pre = btn.closest(".code")?.querySelector("pre");
      if (!pre) return;
      try {
        await navigator.clipboard.writeText(pre.innerText.replace(/\n$/, ""));
        btn.textContent = "Copied";
      } catch {
        btn.textContent = "Failed";
      }
      setTimeout(() => (btn.textContent = "Copy"), 1400);
    });
  }

  // Docs: a picture opens larger over the page instead of leaving it. A picture inside a link to
  // another picture opens that one; inside a link to anything else it keeps its link. Optional:
  // data-large on the <img> loads a larger picture once open (and shows [data-zoom-size]), and
  // data-view gives a link shown as [data-zoom-view].
  const zoom = document.getElementById("zoom");
  if (zoom && zoom.showModal) {
    const isPicture = (url) => /\.(png|jpe?g|webp|svg|gif|avif)$/i.test(url.split(/[?#]/)[0]);
    const shots = [...document.querySelectorAll(".prose img")].filter((img) => {
      const a = img.closest("a");
      return !a || isPicture(a.getAttribute("href") || "");
    });
    const big = zoom.querySelector("[data-zoom-img]");
    const cap = zoom.querySelector("[data-zoom-cap]");
    const sizeNote = zoom.querySelector("[data-zoom-size]");
    const view = zoom.querySelector("[data-zoom-view]");
    let at = 0;
    const open = (i) => {
      at = (i + shots.length) % shots.length;
      const img = shots[at];
      const a = img.closest("a");
      const large = img.dataset.large;
      // The page's own picture at once, the larger one when it has loaded.
      big.src = a ? a.href : img.currentSrc || img.src;
      if (large) {
        const next = new Image();
        next.onload = () => {
          if (shots[at] === img) big.src = large;
        };
        next.src = large;
      }
      big.classList.toggle("zoom--large", Boolean(large));
      if (sizeNote) sizeNote.hidden = !large;
      if (view) {
        view.hidden = !img.dataset.view;
        if (img.dataset.view) view.href = img.dataset.view;
      }
      big.alt = img.alt;
      cap.textContent = img.alt;
      if (!zoom.open) zoom.showModal();
    };
    shots.forEach((img, i) => {
      img.classList.add("zoomable");
      (img.closest("a") || img).addEventListener("click", (e) => {
        if (e.metaKey || e.ctrlKey || e.shiftKey) return;
        e.preventDefault();
        open(i);
      });
    });
    zoom.querySelector("[data-zoom-close]")?.addEventListener("click", () => zoom.close());
    zoom.addEventListener("click", (e) => {
      if (e.target !== big && !e.target.closest("figcaption")) zoom.close();
    });
    zoom.addEventListener("keydown", (e) => {
      if (e.key === "ArrowLeft") open(at - 1);
      if (e.key === "ArrowRight") open(at + 1);
    });
  }

  // Docs: mobile sidebar.
  const menu = document.querySelector("[data-menu]");
  menu?.addEventListener("click", () => {
    const open = document.body.classList.toggle("menu-open");
    menu.setAttribute("aria-expanded", String(open));
  });

  // Docs: a link to something inside a closed <details> opens it first.
  const reveal = () => {
    const target = document.getElementById(decodeURIComponent(location.hash.slice(1)));
    let fold = target?.closest("details:not([open])");
    if (!fold) return;
    for (; fold; fold = fold.parentElement.closest("details:not([open])")) fold.open = true;
    target.scrollIntoView();
  };
  window.addEventListener("hashchange", reveal);
  reveal();

  // Docs: table-of-contents scroll spy.
  const links = [...document.querySelectorAll(".toc a")];
  if (links.length) {
    const heads = links.map((a) => document.getElementById(decodeURIComponent(a.hash.slice(1))));
    const spy = () => {
      let on = 0;
      heads.forEach((h, i) => {
        if (h && h.getBoundingClientRect().top < 120) on = i;
      });
      links.forEach((a, i) => a.classList.toggle("on", i === on));
    };
    document.addEventListener("scroll", spy, { passive: true });
    spy();
  }
})();
