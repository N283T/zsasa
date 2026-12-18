// zsasa site: the scripts that are zsasa's own. The shared ones are in zbiokit.js.
(() => {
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
