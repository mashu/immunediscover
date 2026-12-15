//! Who is answered: the names of the server a request may use, and
//! whether a request for the folder of analyses comes from the page.
//!
//! A browser sends the name it used for the server in `Host`. A page of
//! another site can have its own name point at this computer (DNS
//! rebinding) and would then count as the page of this server; a name
//! the server does not know is therefore refused for every request,
//! the page included. Addresses written in digits cannot be pointed
//! anywhere, and are taken where the server is open to other computers.
//! The port is not compared: a tunnel may bring the page to another
//! port of the computer that opens it.

use std::net::{IpAddr, SocketAddr};

use super::http::{self, Answer, Request};

/// The names of this server that a browser may use.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Reach {
    /// It listens on this computer alone, which it is called by.
    ThisComputer,
    /// It listens where other computers reach it, by its addresses and,
    /// when it was started with a name (`--host`), by that name.
    Network { named: Option<String> },
}

/// The names this computer has for itself.
const OWN_NAMES: [&str; 3] = ["localhost", "127.0.0.1", "::1"];

/// The name in a `Host` header: without the port, and an address of IPv6
/// without its brackets.
fn name_in(host: &str) -> &str {
    match host.strip_prefix('[') {
        Some(rest) => rest.split(']').next().unwrap_or_default(),
        None => host.split(':').next().unwrap_or_default(),
    }
}

impl Reach {
    /// The reach of a server started with `--host` `given` that listens
    /// at `bound`.
    pub fn of(given: &str, bound: SocketAddr) -> Reach {
        if bound.ip().is_loopback() {
            return Reach::ThisComputer;
        }
        let named = given
            .trim()
            .parse::<IpAddr>()
            .is_err()
            .then(|| given.trim().to_ascii_lowercase());
        Reach::Network { named }
    }

    /// Whether a browser that called the server `host` reached it by a
    /// name the server has.
    pub fn admits(&self, host: &str) -> bool {
        let name = name_in(host);
        match self {
            Reach::ThisComputer => OWN_NAMES.contains(&name),
            Reach::Network { named } => {
                OWN_NAMES.contains(&name)
                    || name.parse::<IpAddr>().is_ok()
                    || named
                        .as_deref()
                        .is_some_and(|named| name.eq_ignore_ascii_case(named))
            }
        }
    }

    /// Why a request is not answered at all, or none when it may be.
    pub fn refusal(&self, request: &Request) -> Option<Answer<'static>> {
        if self.admits(&request.host) {
            return None;
        }
        let how = match self {
            Reach::ThisComputer => "open it at http://localhost and the port the server printed when it started",
            Reach::Network { named: Some(_) } => {
                "open it by the name it was started with (--host) or by an address of the computer"
            }
            Reach::Network { named: None } => {
                "open it by an address of the computer, or start the server with --host and the name it is to be opened by"
            }
        };
        Some(http::said(
            403,
            &format!(
                "This server does not answer to the name {}: {how}.",
                name_in(&request.host)
            ),
        ))
    }
}

/// Whether a request for the folder of analyses comes from the page of
/// this server, as far as the browser says: its `Origin`, when it sends
/// one, is the address the request was sent to, and `Sec-Fetch-Site`,
/// when it is sent, says the same. A page of another site that is open
/// in the same browser cannot send other values; a program that is not
/// a browser can, and is not kept out by this.
pub fn from_the_page(request: &Request) -> bool {
    let origin = request
        .origin
        .as_deref()
        .is_none_or(|origin| origin == format!("http://{}", request.host));
    let site = request
        .site
        .as_deref()
        .is_none_or(|site| matches!(site, "same-origin" | "none"));
    origin && site
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bound(address: &str) -> SocketAddr {
        address.parse().unwrap()
    }

    /// A server on this computer alone answers to its three names, with
    /// any port; every other name was pointed at it from elsewhere.
    #[test]
    fn a_server_on_this_computer_answers_to_its_own_names() {
        let reach = Reach::of("127.0.0.1", bound("127.0.0.1:8765"));
        assert_eq!(reach, Reach::ThisComputer);
        assert_eq!(
            Reach::of("localhost", bound("[::1]:8765")),
            Reach::ThisComputer
        );
        for host in [
            "localhost",
            "localhost:8765",
            "127.0.0.1:9000",
            "[::1]:8765",
            "[::1]",
        ] {
            assert!(reach.admits(host), "{host}");
        }
        for host in [
            "elsewhere.example:8765",
            "localhost.elsewhere.example",
            "127.0.0.1.nip.io",
            "127.1",
            "0.0.0.0:8765",
            "LOCALHOST",
            "evil@localhost",
            "",
        ] {
            assert!(!reach.admits(host), "{host}");
        }
    }

    /// Open to other computers, the server answers to addresses in
    /// digits and to the name it was started with, never to a name that
    /// was pointed at it.
    #[test]
    fn a_server_open_to_other_computers_answers_to_its_addresses_and_its_name() {
        let any = Reach::of("0.0.0.0", bound("0.0.0.0:8765"));
        assert_eq!(any, Reach::Network { named: None });
        for host in [
            "10.1.2.3:8765",
            "192.168.0.7",
            "[fe80::1]:8765",
            "localhost:8765",
            "127.0.0.1",
        ] {
            assert!(any.admits(host), "{host}");
        }
        for host in ["server.lab:8765", "evil.example", "10.1.2.3.nip.io"] {
            assert!(!any.admits(host), "{host}");
        }
        let named = Reach::of("Server.Lab", bound("10.1.2.3:8765"));
        assert_eq!(
            named,
            Reach::Network {
                named: Some("server.lab".to_string())
            }
        );
        for host in ["server.lab:8765", "SERVER.lab", "10.1.2.3:8765"] {
            assert!(named.admits(host), "{host}");
        }
        assert!(!named.admits("evil.example:8765"));
    }

    #[test]
    fn a_name_the_server_does_not_have_is_refused_with_what_to_do() {
        let request =
            |host: &str| http::parse(&format!("GET / HTTP/1.1\r\nHost: {host}\r\n\r\n")).unwrap();
        assert!(Reach::ThisComputer
            .refusal(&request("localhost:8765"))
            .is_none());
        let refused = Reach::ThisComputer
            .refusal(&request("evil.example:8765"))
            .unwrap();
        assert_eq!(refused.status, 403);
        let words = String::from_utf8_lossy(refused.body.held()).into_owned();
        assert!(
            words.contains("evil.example") && words.contains("http://localhost"),
            "{words}"
        );
        let refused = Reach::Network { named: None }
            .refusal(&request("server.lab"))
            .unwrap();
        assert!(String::from_utf8_lossy(refused.body.held()).contains("--host"));
    }

    #[test]
    fn a_request_from_another_page_does_not_reach_the_folder() {
        let from = |origin: Option<&str>, site: Option<&str>| {
            let mut request =
                http::parse("PUT /workdir/a HTTP/1.1\r\nHost: localhost:8765\r\n\r\n").unwrap();
            request.origin = origin.map(str::to_string);
            request.site = site.map(str::to_string);
            from_the_page(&request)
        };
        assert!(from(Some("http://localhost:8765"), Some("same-origin")));
        assert!(from(None, Some("none")));
        assert!(from(None, None));
        for (origin, site) in [
            (Some("https://elsewhere.example"), Some("cross-site")),
            (None, Some("cross-site")),
            (None, Some("same-site")),
            (Some("null"), None),
            (Some("http://localhost:9999"), None),
            (Some("https://localhost:8765"), None),
        ] {
            assert!(!from(origin, site), "{origin:?} {site:?}");
        }
    }
}
