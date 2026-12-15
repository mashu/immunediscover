// Lets the program use all cores of the computer.
//
// A browser lets workers share memory, which threads need, only on a page
// that asks to be kept apart from other sites. A page asks with two
// headers on everything it is made of. The server of this page cannot be
// told to send them, so this service worker adds them on the way: every
// file of the page is fetched as before and handed on with the headers.
// Nothing is stored and nothing else is changed.
//
// The page itself is checked with the server on every load. Everything
// else it is made of has an address that changes with it (the copy for a
// web server puts the code in a folder named after its version), so a
// page that is the latest never runs the code or the program of an older
// one. A page also keeps the service worker it was loaded with: a new
// one waits until no page of the old one is open. Only the first one
// serves at once, so that isolate.js can load the page through it.

self.addEventListener('install', () => {
  if (!self.registration.active) self.skipWaiting();
});
self.addEventListener('activate', (event) => event.waitUntil(self.clients.claim()));

/** The page itself asked for afresh; a browser that cannot ask so fetches it as it is. */
function afresh(request) {
  if (request.mode !== 'navigate') return fetch(request);
  let checked = request;
  try {
    checked = new Request(request, { cache: 'no-cache' });
  } catch {
    // An older browser takes no changes to the request for a page.
  }
  return fetch(checked);
}

self.addEventListener('fetch', (event) => {
  const request = event.request;
  if (request.cache === 'only-if-cached' && request.mode !== 'same-origin') return;
  event.respondWith(
    afresh(request).then((answer) => {
      if (answer.status === 0) return answer;
      const headers = new Headers(answer.headers);
      headers.set('Cross-Origin-Embedder-Policy', 'require-corp');
      headers.set('Cross-Origin-Opener-Policy', 'same-origin');
      return new Response(answer.body, { status: answer.status, statusText: answer.statusText, headers });
    }),
  );
});
