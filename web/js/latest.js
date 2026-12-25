// Files of the page as the server has them now.
//
// A browser keeps what it fetched for a while. Left to itself it can run
// the page of today with the program or the example plate of yesterday.
// Asked this way it first checks whether its copy is still the latest;
// an unchanged file is not sent again. `signal` breaks it off.

export const latest = (url, signal) => fetch(url, { cache: 'no-cache', signal });

/**
 * The address of a file that comes with the code of the page: the
 * program (`bin/`), the example plate (`example/`), the alleles
 * (`db/`). They lie beside the folder of the code (`js/`), not
 * necessarily beside the page: the copy for a web server
 * (`scripts/web-app.sh copy`) puts the code and these files in a folder
 * named after their version, so that the code of one version never runs
 * the program or the files of another.
 */
export const ofPage = (path) => new URL(`../${path}`, import.meta.url).href;
