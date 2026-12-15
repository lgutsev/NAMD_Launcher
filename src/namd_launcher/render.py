"""``inamd render``: one window's ``namd_campaign.yaml`` from a template and a window table.

Standard library only. The one implementation of the ``render_campaign.py``
helper desk packages used to carry (PD045, PD057); the text it writes, and so
its sha256, is the same.

The window table is a JSON file with a ``windows`` list. Each window entry
carries ``id``, ``system``, ``window``, ``times_ps`` ([t0, t1]), ``nelect``,
``vbm``, ``cbm``, ``bmin``, ``bmax``, ``bmin_stored``, ``bmax_stored`` and
``inicon_seed``. The template uses ``@NAME@`` placeholders:

    @ID@ @SYSTEM@ @WINDOW@ @T0@ @T1@ @NELECT@ @VBM@ @CBM@
    @BMIN@ @BMAX@ @BMIN_STORED@ @BMAX_STORED@ @SEED@

(T0 and T1 are printed with three decimals.) A placeholder left unfilled is
refused, and so is a window whose bands are not the three-band layout
VBM, CBM = VBM+1, CBM+1 with VBM = NELECT/2 strictly inside the stored range.
``--four-band`` renders the sensitivity window VBM-1 .. CBM+1 (BMIN = VBM-1)
from the same entry; the seed stays the window's own.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
from pathlib import Path
from typing import Any

from .cli import register
from .errors import ConfigurationError, SafetyError

PLACEHOLDER = re.compile(r"@([A-Z0-9_]+)@")


def load_windows(config: str | Path) -> dict[str, Any]:
    with open(config, encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, dict) or not isinstance(data.get("windows"), list):
        raise ConfigurationError(f"{config}: expected a JSON object with a 'windows' list")
    return data


def find_window(config_data: dict[str, Any], window_id: str) -> dict[str, Any]:
    for entry in config_data["windows"]:
        if entry.get("id") == window_id:
            return entry
    raise ConfigurationError(f"no window {window_id!r} in the window table")


def window_values(entry: dict[str, Any], *, four_band: bool = False) -> dict[str, Any]:
    """Placeholder values for one window entry."""

    try:
        return {
            "ID": entry["id"],
            "SYSTEM": entry["system"],
            "WINDOW": entry["window"],
            "T0": f"{entry['times_ps'][0]:.3f}",
            "T1": f"{entry['times_ps'][1]:.3f}",
            "NELECT": entry["nelect"],
            "VBM": entry["vbm"],
            "CBM": entry["cbm"],
            "BMIN": entry["vbm"] - 1 if four_band else entry["bmin"],
            "BMAX": entry["bmax"],
            "BMIN_STORED": entry["bmin_stored"],
            "BMAX_STORED": entry["bmax_stored"],
            "SEED": entry["inicon_seed"],
        }
    except KeyError as exc:
        raise ConfigurationError(f"window {entry.get('id')!r} has no {exc.args[0]!r}") from None


def check_band_layout(entry: dict[str, Any], *, four_band: bool = False) -> None:
    """Refuse a window that is not VBM, CBM, CBM+1 with VBM = NELECT/2 inside the stored range."""

    bmin = entry["vbm"] - 1 if four_band else entry["bmin"]
    ok = (
        entry["bmin"] == entry["vbm"]
        and entry["cbm"] == entry["vbm"] + 1
        and entry["bmax"] == entry["vbm"] + 2
        and entry["bmin_stored"] < bmin
        and entry["bmax_stored"] > entry["bmax"]
        and entry["nelect"] == 2 * entry["vbm"]
    )
    if not ok:
        raise ConfigurationError(
            f"window {entry['id']}: bands are not VBM, CBM, CBM+1 with VBM = NELECT/2 inside the stored window"
        )


def fill_template(template: str, values: dict[str, Any]) -> str:
    """Replace every ``@NAME@`` found in ``values``; refuse any placeholder left over."""

    text = PLACEHOLDER.sub(lambda m: str(values[m.group(1)]) if m.group(1) in values else m.group(0), template)
    left = sorted(set(PLACEHOLDER.findall(text)))
    if left:
        raise ConfigurationError("unfilled placeholders: " + ", ".join(f"@{name}@" for name in left))
    return text


def render_window(template: str, entry: dict[str, Any], *, four_band: bool = False) -> str:
    check_band_layout(entry, four_band=four_band)
    return fill_template(template, window_values(entry, four_band=four_band))


def render_campaign(
    config: str | Path, template: str | Path, window_id: str, out: str | Path, *, four_band: bool = False
) -> dict[str, Any]:
    if os.path.exists(out):
        raise SafetyError(f"{out} exists; never overwritten")
    entry = find_window(load_windows(config), window_id)
    text = render_window(Path(template).read_text(encoding="utf-8"), entry, four_band=four_band)
    with open(out, "x", encoding="utf-8", newline="\n") as handle:
        handle.write(text)
    return {
        "window": entry["id"],
        "bands": [entry["vbm"] - 1 if four_band else entry["bmin"], entry["bmax"]],
        "stored": [entry["bmin_stored"], entry["bmax_stored"]],
        "seed": entry["inicon_seed"],
        "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
    }


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def _cmd_campaign(args: argparse.Namespace) -> int:
    result = render_campaign(args.config, args.template, args.window, args.out, four_band=args.four_band)
    print(json.dumps(result))
    return 0


def _cmd_get(args: argparse.Namespace) -> int:
    entry = find_window(load_windows(args.config), args.window)
    if args.key not in entry:
        raise ConfigurationError(f"window {args.window!r} has no {args.key!r}")
    value = entry[args.key]
    print(json.dumps(value) if isinstance(value, (dict, list)) else value)
    return 0


@register
def _register(commands: Any, add_campaign_option: Any) -> None:
    parser = commands.add_parser("render", help="Render a window's namd_campaign.yaml from a template")
    sub = parser.add_subparsers(dest="render_command", required=True)

    camp = sub.add_parser("campaign", help="Fill the template's @NAME@ placeholders from one window entry")
    camp.add_argument("window", help="window id in the table")
    camp.add_argument("out", help="namd_campaign.yaml to write; never overwritten")
    camp.add_argument("--config", required=True, help="JSON window table (a 'windows' list)")
    camp.add_argument("--template", required=True, help="campaign template with @NAME@ placeholders")
    camp.add_argument("--four-band", action="store_true", help="BMIN = VBM - 1 (sensitivity window)")
    camp.set_defaults(func=_cmd_campaign)

    get = sub.add_parser("get", help="Print one field of a window entry (for job scripts)")
    get.add_argument("window")
    get.add_argument("key")
    get.add_argument("--config", required=True)
    get.set_defaults(func=_cmd_get)
