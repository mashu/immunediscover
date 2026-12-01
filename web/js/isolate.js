// Asks the browser to let the program use all cores (see sw.js). On the
// first visit the page is loaded once more, so that it arrives through
// the service worker; that happens before anything is shown. Where the
// browser does not go along (private windows of some browsers), the page
// works as it is, on one thread.

(() => {
  if (window.crossOriginIsolated || !window.isSecureContext || !('serviceWorker' in navigator)) return;
  // Already loaded through the service worker and still not kept apart:
  // this browser will not do it. Loading again would change nothing.
  if (navigator.serviceWorker.controller) return;
  const again = () => window.location.reload();
  navigator.serviceWorker.addEventListener('controllerchange', again, { once: true });
  navigator.serviceWorker.register('sw.js').then((registration) => {
    // The service worker was there, but this load went past it (a forced
    // reload does that).
    if (registration.active && !navigator.serviceWorker.controller) again();
  }).catch(() => {});
})();
