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
