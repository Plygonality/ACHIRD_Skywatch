"""Guards on scientific classification (integrity rules).

The ladder in :class:`~achird.core.vocabulary.ScientificClass` is enforced here:

=============================================  ====================================================
Class                                          Requirement
=============================================  ====================================================
DETECTED_SIGNAL                                none
TECHNICALLY_VALIDATED_CANDIDATE                status ≥ VALIDATED
KNOWN_ASTRONOMICAL_OBJECT                      crossmatch evidence with a MATCHED catalogue
UNUSUAL_KNOWN_OBJECT                           as KNOWN + named person + investigation evidence
UNCATALOGUED_CANDIDATE                         crossmatch evidence: ≥1 COVERED catalogue queried,
                                               no MATCHED/AMBIGUOUS, no QUERY_FAILED; status ≥ VALIDATED
POTENTIALLY_INTERESTING_ASTROPHYSICAL_         named person; status ≥ INVESTIGATED
CANDIDATE
INDEPENDENTLY_VERIFIED_FINDING                 status ≥ INDEPENDENTLY_REVIEWED; independent_review evidence
CONFIRMED_DISCOVERY                            status PUBLICATION_READY; independent_review AND
                                               external_reference evidence; named person
=============================================  ====================================================

Synthetic and simulated data cannot rise above TECHNICALLY_VALIDATED_CANDIDATE:
their coordinates and catalogues are not the sky. UNVERIFIED data cannot rise
above POTENTIALLY_INTERESTING until its provenance is established (download it
through ACHIRD, or record the acquisition).
"""

from __future__ import annotations

from achird.core.errors import ScientificGuardError
from achird.core.vocabulary import CandidateStatus as S
from achird.core.vocabulary import DataKind
from achird.core.vocabulary import ScientificClass as C

ORDER = [
    S.DETECTED,
    S.SCREENED,
    S.VALIDATED,
    S.CROSS_MATCHED,
    S.INVESTIGATED,
    S.INDEPENDENTLY_REVIEWED,
    S.PUBLICATION_READY,
]
CLASS_ORDER = list(C)
SOFTWARE_MAX = {
    C.DETECTED_SIGNAL,
    C.TECHNICALLY_VALIDATED_CANDIDATE,
    C.KNOWN_ASTRONOMICAL_OBJECT,
    C.UNCATALOGUED_CANDIDATE,
}


def _at_least(status: str, minimum: S) -> bool:
    s = S(status)
    return s in ORDER and ORDER.index(s) >= ORDER.index(minimum)


def is_human(actor: str) -> bool:
    """Whether an actor is taken as a named person. The names of the software, old and new, are not."""
    return bool(actor) and actor.strip().lower() not in ("software", "achird", "astron", "")


def check_classification(cand: dict, cls: C, actor: str, evidence_ids: list[int]) -> None:
    """Raise :class:`ScientificGuardError` unless the candidate may get this class from this actor."""
    evidence = {e["id"]: e for e in cand["evidence"]}
    bad = [i for i in evidence_ids if i not in evidence]
    if bad:
        raise ScientificGuardError(f"Evidence {bad} does not belong to {cand['candidate_id']}.")
    cited = [evidence[i] for i in evidence_ids]
    problem = _refused_whatever_the_evidence(cand, cls, actor) or _missing_requirement(
        cand["status"], cls, cited
    )
    if problem:
        raise ScientificGuardError(f"{cls.value} refused for {cand['candidate_id']}: {problem}")


def _refused_whatever_the_evidence(cand: dict, cls: C, actor: str) -> str | None:
    """Why the status, the kind of data or the actor rules this class out, or None."""
    kind = DataKind(cand["data_kind"])
    rank = CLASS_ORDER.index
    if cand["status"] == S.REJECTED.value and cls != C.DETECTED_SIGNAL:
        return "candidate is REJECTED."
    if kind in (DataKind.SYNTHETIC, DataKind.SIMULATION) and rank(cls) > rank(
        C.TECHNICALLY_VALIDATED_CANDIDATE
    ):
        return f"data kind is {kind.value}; synthetic/simulated data cannot support claims about the sky."
    if kind == DataKind.UNVERIFIED and rank(cls) > rank(C.POTENTIALLY_INTERESTING_ASTROPHYSICAL_CANDIDATE):
        return "data provenance is UNVERIFIED; establish that it is an archive observation first."
    if cls not in SOFTWARE_MAX and not is_human(actor):
        return "this class must be assigned by a named person."
    return None


def _missing_requirement(status: str, cls: C, cited: list[dict]) -> str | None:
    """What the ladder in the module docstring asks for and the candidate lacks, or None."""
    kinds = {e["kind"] for e in cited}
    if cls == C.TECHNICALLY_VALIDATED_CANDIDATE:
        return _status_below(status, S.VALIDATED)
    if cls in (C.KNOWN_ASTRONOMICAL_OBJECT, C.UNUSUAL_KNOWN_OBJECT):
        if not any("MATCHED" in _statuses(e) for e in cited if e["kind"] == "crossmatch"):
            return "needs cited crossmatch evidence containing a MATCHED catalogue."
        investigated = kinds & {"manual_review", "multiwavelength", "time_domain", "spectroscopy"}
        if cls == C.UNUSUAL_KNOWN_OBJECT and not investigated:
            return "needs investigation evidence explaining what is unusual."
    if cls == C.UNCATALOGUED_CANDIDATE:
        return _status_below(status, S.VALIDATED) or _counterpart_not_excluded(cited)
    if cls == C.POTENTIALLY_INTERESTING_ASTROPHYSICAL_CANDIDATE:
        return _status_below(status, S.INVESTIGATED)
    if cls == C.INDEPENDENTLY_VERIFIED_FINDING:
        lacking = None if "independent_review" in kinds else "needs cited independent_review evidence."
        return _status_below(status, S.INDEPENDENTLY_REVIEWED) or lacking
    if cls == C.CONFIRMED_DISCOVERY:
        if status != S.PUBLICATION_READY.value:
            return f"status must be PUBLICATION_READY (is {status})."
        if not {"independent_review", "external_reference"} <= kinds:
            return (
                "needs cited independent_review AND external_reference evidence (e.g. a refereed paper "
                "or community report)."
            )
    return None


def _status_below(status: str, minimum: S) -> str | None:
    return None if _at_least(status, minimum) else f"status must be at least {minimum.value} (is {status})."


def _counterpart_not_excluded(cited: list[dict]) -> str | None:
    """Why the cited crossmatches do not show that the candidate is missing from the catalogues, or None."""
    crossmatches = [e for e in cited if e["kind"] == "crossmatch"]
    if not crossmatches:
        return "needs cited crossmatch evidence."
    found = set().union(*(_statuses(e) for e in crossmatches))
    if found & {"MATCHED", "AMBIGUOUS"}:
        return "a catalogue counterpart (MATCHED/AMBIGUOUS) exists."
    if "NOT_QUERIED" in found:
        return "at least one catalogue was not asked; run the cross-match again."
    if "QUERY_FAILED" in found:
        return "at least one catalogue query failed; re-run it."
    if "NO_MATCH" not in found:
        return "no covering catalogue returned NO_MATCH (only NOT_COVERED/NO_COORDINATES)."
    return None


def _statuses(evidence: dict) -> set[str]:
    p = evidence.get("payload") or {}
    rows = p.get("summary") if isinstance(p, dict) else None
    if isinstance(rows, list):
        return {r.get("status") for r in rows if isinstance(r, dict)}
    if isinstance(p, dict) and "statuses" in p:
        return set(p["statuses"])
    return set()
