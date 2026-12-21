// Add a Copy button to every prompt and code block.
document.querySelectorAll('.bx-prompt pre, details pre').forEach(function (pre) {
  var b = document.createElement('button');
  b.type = 'button'; b.className = 'bx-copy-btn'; b.textContent = 'Copy';
  b.addEventListener('click', function () {
    navigator.clipboard.writeText(pre.innerText).then(function () {
      b.textContent = 'Copied'; setTimeout(function () { b.textContent = 'Copy'; }, 1200);
    });
  });
  pre.parentNode.style.position = 'relative';
  pre.parentNode.insertBefore(b, pre);
});

// Add a Listen button to every prompt that has a recording (made by tools/prompt_audio.py).
// Recordings are named by a hash of the prompt text, so an edited prompt never plays old audio.
(function () {
  var base = document.querySelector('script[src*="course.js"]').src.replace(/js\/course\.js.*$/, 'prompts/');
  var pres = document.querySelectorAll('.bx-prompt pre');
  if (!pres.length) return;
  function key(text) {                                   // FNV-1a, same as in prompt_audio.py
    var h = 0x811C9DC5, t = text.replace(/\s+/g, ' ').trim();
    for (var i = 0; i < t.length; i++) h = Math.imul(h ^ t.charCodeAt(i), 0x01000193) >>> 0;
    return ('0000000' + h.toString(16)).slice(-8);
  }
  var audio = new Audio(), current = null;
  function show(b, playing) {
    b.textContent = playing ? '❚❚ Pause' : '▶ Listen';
    b.setAttribute('aria-label', playing ? 'Pause this prompt' : 'Listen to this prompt');
  }
  audio.addEventListener('play', function () { show(current, true); });
  audio.addEventListener('pause', function () { show(current, false); });
  fetch(base + 'index.json').then(function (r) { return r.json(); }).then(function (have) {
    pres.forEach(function (pre) {
      var k = key(pre.textContent);
      if (have.indexOf(k) < 0) return;
      var b = document.createElement('button');
      b.type = 'button'; b.className = 'bx-play-btn'; show(b, false);
      b.addEventListener('click', function () {
        if (current === b) { if (audio.paused) audio.play(); else audio.pause(); return; }
        if (current) { audio.pause(); show(current, false); }   // one prompt at a time
        current = b; audio.src = base + k + '.mp3'; audio.play();
      });
      pre.closest('.bx-prompt').querySelector('p').appendChild(b);   // next to the "Prompt" label
    });
  });
})();
