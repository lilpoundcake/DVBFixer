# Administrative API

[Operator guide](../administration/README.md) · [Session protocol](sessions.md)

These are the routes used by `/admin` on persistent `oneq-full` in password
mode. They require a current administrator session with the password change
completed. A signed-in ordinary user receives `403`. Use the console for
mutations; the GUI payloads are outside the generated OpenAPI contract.

Paths below are relative to `/api/v1/admin/`.

| Method and path | Purpose |
|---|---|
| `GET overview` | Users, storage settings, usage, current administrator, legacy owner and service version. |
| `GET logs`, `GET audit` | Latest 500 account access records or audit events respectively. |
| `POST users`, `POST settings` | Account lifecycle and session revocation, or storage and trash policy. |
| `GET trash`, `POST trash` | List or act on trash for the `owner` query parameter. |
| `GET files`, `GET preview`, `GET download` | Read a `workspace` by ID and a workspace-relative `file` query parameter. Omit `file` to list the root. |
| `GET bundle` | Download a debug archive for `workspace` and `job` IDs. |
| `POST cancel` | Request cancellation for `workspace` and `job` IDs. Check the final job status separately. |

File access is audited. Preview reads up to 128 KiB from the end of `.log`
files or the beginning of other files. Check `truncated` before interpreting
a partial report. Treat downloads and audit targets as confidential.
