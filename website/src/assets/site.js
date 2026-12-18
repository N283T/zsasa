// zsasa site: the scripts that are zsasa's own. The shared ones are in zbiokit.js.
(() => {
  // The canvas pictures (surface.js, slice.js) redraw on "themechange". The shell's
  // theme toggle only sets data-theme, so announce every change of it.
  new MutationObserver(() => window.dispatchEvent(new Event("themechange"))).observe(
    document.documentElement,
    { attributes: true, attributeFilter: ["data-theme"] },
  );

  // Reveal-on-scroll (bar chart).
  const reveal = document.querySelectorAll("[data-reveal]");
  if (reveal.length) {
    const io = new IntersectionObserver(
      (entries) => {
        for (const e of entries) {
          if (e.isIntersecting) {
            e.target.classList.add("in");
            io.unobserve(e.target);
          }
        }
      },
      { threshold: 0.25 },
    );
    reveal.forEach((el) => io.observe(el));
  }
})();
