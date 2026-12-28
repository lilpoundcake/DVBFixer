# API authentication and workspace roles

[API guide](../api.md) · [Password sessions](sessions.md) · [Administration](../administration/README.md)

Call `GET /api/health` without credentials. Use the exact path without a
query string. Check these fields before prompting the user:

| `authenticationRequired` | `passwords` | Client action |
|---|---|---|
| `false` | absent | Use the implicit `local` identity on the trusted local server. |
| `true` | absent | Send a bearer token on protected requests. |
| `true` | `true` | Follow the [same-origin sign-in flow](sessions.md). Bearer credentials cannot authenticate here. |

Confirm `principal.id` with `GET /api/session` before opening a workspace.
Use HTTPS for remote connections. Keep passwords, tokens, cookies and session
headers out of URLs, logs, manifests and support reports.

## Bearer credentials

Send `Authorization: Bearer <token>` on every protected request, including
downloads and job event streams. A missing or invalid token returns `401`
with `WWW-Authenticate: Bearer`. The browser GUI stores the token in
`sessionStorage`. Clearing it signs out that client; a copied token remains
valid until the server configuration changes.

Operators: generate a separate random 32-byte token for each principal. See
[OneQ deployment](../../deploy/oneq/DEPLOYMENT.md) for a generator and secret
delivery instructions. Standalone uses the same `DVBFIXER_AUTH_PRINCIPALS`
JSON format. Replace the placeholder with the lowercase SHA-256 hex digest
of the **43-character base64url token string**:

```json
{"version":1,"principals":[{"id":"alice","tokenSha256":"<64 hex digits>"}]}
```

Set `DVBFIXER_LEGACY_WORKSPACE_OWNER` explicitly for multiple principals.
Preserve IDs and case when rotating credentials. Replace the digest, restart
the service and verify the new token and rejection of the old one.

## Workspace roles

`GET /api/workspaces` lists accessible workspaces. Read the current manifest
with `GET /api/workspaces/{workspaceId}`. Use its stable ID, regardless of
the project's display name or storage directory.

| Access | Allowed operations |
|---|---|
| Unlisted | Workspace is hidden; direct access returns `404`. |
| `reader` | Inspect files and job records, download results and follow events. Writes return `403`. |
| `writer` | Reader operations plus imports, edits, job submission and cancellation. |
| Owner | Writer operations plus managing sharing and deleting the workspace. |

The owner changes sharing with `PATCH /api/workspaces/{workspaceId}/acl`.
Send the current `revision` and the complete desired `acl` array. Omit the
owner. For example, to grant one reader and remove all other grants:

```json
{"revision":7,"acl":[{"principalId":"bob","role":"reader"}]}
```

On `409`, reload and reconcile intervening changes before retrying.
Administrator privileges apply through [dedicated routes](admin.md);
ordinary workspace requests still check the manifest.
