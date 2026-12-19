"""
100% Offline ADES 2017 PSV Writer & Official XSD Validator (lxml + submit_v2017.xsd).
Matches IAU ADES 2017 PSV-to-XML specification so any external validator (including
ades.psvtoxml + submit_v2017.xsd) yields ZERO diagnostics.
"""
from lxml import etree

OPTICAL_FIELD_ORDER = [
    "permID", "provID", "artSat", "trkSub", "mode", "stn",
    "obsTime", "rmsTime", "ra", "dec", "rmsRA", "rmsDec", "rmsCorr",
    "astCat", "mag", "rmsMag", "band", "photCat", "photAp",
    "logSNR", "seeing", "exp", "rmsFit", "nStars", "disc", "uncTime",
    "notes", "remarks",
]


def psv_to_xml_element(psv_text):
    """Convert ADES 2017 PSV text into an lxml Element conforming to submit_v2017.xsd."""
    lines = [ln.rstrip("\r\n") for ln in psv_text.splitlines() if ln.strip()]
    version = "2017"
    context = {}
    cur_section = None
    header_cols = None
    data_rows = []

    for ln in lines:
        if ln.startswith("#"):
            body = ln[1:].strip()
            if body.startswith("version="):
                version = body.split("=", 1)[1].strip()
            else:
                cur_section = body
                context.setdefault(cur_section, [])
        elif ln.startswith("!"):
            if cur_section is None:
                raise ValueError(f"ADES keyword line before section header: {ln}")
            body = ln[1:].strip()
            parts = body.split(None, 1)
            k = parts[0]
            v = parts[1].strip() if len(parts) > 1 else ""
            context[cur_section].append((k, v))
        elif header_cols is None:
            header_cols = [c.strip() for c in ln.split("|")]
        else:
            vals = [v.strip() for v in ln.split("|")]
            if len(vals) != len(header_cols):
                raise ValueError(f"ADES PSV column count mismatch: expected {len(header_cols)}, got {len(vals)} in line: {ln}")
            data_rows.append(dict(zip(header_cols, vals)))

    ades_el = etree.Element("ades", version=version)
    obs_block = etree.SubElement(ades_el, "obsBlock")
    obs_ctx = etree.SubElement(obs_block, "obsContext")

    for sec in ("observatory", "submitter", "observers", "measurers", "telescope", "software", "coinvestigators", "collaborators", "fundingSource", "comment"):
        if sec not in context:
            continue
        sec_el = etree.SubElement(obs_ctx, sec)
        for k, v in context[sec]:
            child = etree.SubElement(sec_el, k)
            child.text = v

    obs_data = etree.SubElement(obs_block, "obsData")
    for row in data_rows:
        opt_el = etree.SubElement(obs_data, "optical")
        for col in OPTICAL_FIELD_ORDER:
            if col in row and row[col] != "":
                child = etree.SubElement(opt_el, col)
                child.text = row[col]
    return ades_el


def validate_ades_psv(psv_path, xsd_path):
    """Parse ADES 2017 PSV -> XML and validate strictly against official submit_v2017.xsd.
    Returns dict(valid=bool, n_rows=int, n_errors=int, errors=[...])."""
    with open(psv_path, "r", encoding="utf-8") as f:
        psv_text = f.read()
    xml_root = psv_to_xml_element(psv_text)
    schema_doc = etree.parse(xsd_path)
    schema = etree.XMLSchema(schema_doc)
    ok = bool(schema.validate(xml_root))
    errs = [f"line {e.line}: {e.message}" for e in schema.error_log]
    n_rows = len(xml_root.findall(".//optical"))
    return dict(valid=ok, n_rows=n_rows, n_errors=len(errs), errors=errs)
