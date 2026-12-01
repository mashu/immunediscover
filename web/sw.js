// Lets the program use all cores of the computer.
//
// A browser lets workers share memory, which threads need, only on a page
// that asks to be kept apart from other sites. A page asks with two
// headers on everything it is made of. The server of this page cannot be
// told to send them, so this service worker adds them on the way: every
// file of the page is fetched as before and handed on with the headers.
// Nothing is stored and nothing is changed.

self.addEventListener('install', () => self.skipWaiting());
self.addEventListener('activate', (event) => event.waitUntil(self.clients.claim()));

self.addEventListener('fetch', (event) => {
  const request = event.request;
  if (request.cache === 'only-if-cached' && request.mode !== 'same-origin') return;
  event.respondWith(
    fetch(request).then((answer) => {
      if (answer.status === 0) return answer;
      const headers = new Headers(answer.headers);
      headers.set('Cross-Origin-Embedder-Policy', 'require-corp');
      headers.set('Cross-Origin-Opener-Policy', 'same-origin');
      return new Response(answer.body, { status: answer.status, statusText: answer.statusText, headers });
    }),
  );
});
