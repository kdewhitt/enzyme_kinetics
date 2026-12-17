"""Commands of the janitor CLI, one package per family.

Each family holds `arguments.py`, the tyro argument models read while parsing, and
`handlers.py`, whose `HANDLERS` maps each leaf model to the function that runs it.
`janitor.cli.dispatch` imports a handlers module only when one of its commands runs.

- naming: tidy, rename, acronyms.
- organize: move, flatten, prune, scaffold.
- markers: the markers group (inspect, add, delete, rename).
- config: the config group (path, spellings), read-only queries.

`settings.py` is shared by every family: it finds and reads `janitor.toml` and holds the
packaged defaults that argument models show in help.
"""
