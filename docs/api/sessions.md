# Password sessions

[Authentication](authentication.md) · [Admin API](admin.md) · [Errors](errors.md)

This flow applies when `GET /api/health` reports `passwords: true`. Use
one HTTPS origin for the GUI and API. All requests below require
`X-Dvb-Client: workspace`. If the browser supplies `Sec-Fetch-Site`, it
must be `same-origin`. Adding a CORS origin cannot enable cross-site login.

1. `POST /api/account/login` with JSON fields `id`, `password` and optional
   boolean `remember`. On success, preserve the `__Host-dvbfixer` cookie
   (`Secure`, `HttpOnly`, `SameSite=Strict`, path `/`). The session expires
   after 24 hours; `remember: true` sets a persistent cookie and 30-day expiry.
2. `GET /api/session` with the cookie. Read `principal` and the opaque `tab`
   value. Bind the current page to that value in memory.
3. Include the cookie, `X-Dvb-Client: workspace` and `X-Dvb-Session: <tab>`
   on subsequent protected requests, including downloads, metrics and SSE.
   Use a streaming HTTP client that supports headers or poll the job record.
4. If `principal.reset` is true, change the temporary password or log out.
   Other operations return `403` until the change. Sign in again after
   changing the password.

| Operation | Effect |
|---|---|
| `GET /api/account` | Read storage usage, effective quota and sessions. |
| `POST /api/account/profile` | Update `name` and `email` together. |
| `POST /api/account/password` | Send `old` and a different `password` (12–256 characters). Revokes all sessions. |
| `POST /api/account/revoke-others` | Keep only this session. |
| `POST /api/account/revoke` | Revoke every session, including this one. |
| `POST /api/account/logout` | End this session and clear its cookie. |
| `GET` or `POST /api/account/trash` | Inspect or manage the signed-in owner's trash. |

Five failed login attempts lock an account for 15 minutes. A `401` during
use can mean expiry, revocation or a changed cookie after another tab signed
in. Discard the old page state and confirm the identity again. Never replay
a pending write under a different account. The GUI reloads on session loss.
