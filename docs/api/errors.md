# API errors and recovery

[API guide](../api.md) · [Authentication](authentication.md) · [Sessions](sessions.md)

Record the HTTP status and `X-Request-Id`. V1 workflow errors generally
include `error.code`, `error.message` and `error.requestId` as in the
[naming example](../api.md#naming-conversion). Middleware, workspace and
account routes can return a string in `error`; proxies can return non-JSON.
Check the status before parsing. Remove secrets and scientific data from
support reports.

| Status | What to check |
|---|---|
| `400`, `415` | Check JSON syntax, content type, request schema and input format. |
| `401` | Verify the authentication mode and current session. Stop automatic retries. |
| `403` | Check origin, session headers, mandatory password change and required role. |
| `404` | Verify the route exists for this profile, then check workspace ID and sharing. OneQ omits OpenAPI. |
| `409` | Reload stale revisions, recheck changed inputs or wait for an incompatible active run. |
| `413` | Check ingress, upload and operation-specific byte limits. |
| `422` | `PILOT_OPERATION_DENIED` is the historical code for a Full or Demo policy denial. Recheck `/api/dvbfixer-spec`, inputs and options. For scientific errors inspect the specific code. |
| `429` | Respect `Retry-After` when supplied. Check shared proxy traffic and sign-in concurrency. |
| `503` | Check storage health, request tracking and process admission before retrying. |
| `504` | Check operation timeouts and proxy deadlines. |
| `507` | Check workspace and owner usage, aggregate quota, trash and free-space reserve. |

A `202` acknowledges a job. Follow its record to completion, including
scientific outcomes. If submission times out, list workspace jobs before
resubmitting to avoid duplicate work. See [limits](../api.md#limits) and
[naming errors](../api.md#naming-errors).
