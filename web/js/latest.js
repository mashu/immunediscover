// Files of the page as the server has them now.
//
// A browser keeps what it fetched for a while. Left to itself it can run
// the page of today with the program or the example plate of yesterday.
// Asked this way it first checks whether its copy is still the latest;
// an unchanged file is not sent again.

export const latest = (url) => fetch(url, { cache: 'no-cache' });
