"""Read only the invented native diagnostic_evidence_bridge test projection on stdin."""
import sys

from chemflow.project_assays import check
from chemflow.projects import decode
from chemflow.project_diagnostics import verify


def main():
    output = sys.stdin.buffer.read(65537)
    check(len(output) <= 65536, "Unexpected native output size.")
    lines = [line for line in output.decode("utf-8").splitlines() if line.startswith("DIAGNOSTICS=")]
    check(len(lines)==1 and b"1 passed; 0 failed" in output, "Missing native software test result.")
    doc = decode(lines[0].split("=",1)[1])
    check(doc["schema"]=="oxiranyl-study-evidence/2" and doc["key"]=="fixture"
          and doc["source"]["model"]=="helix" and doc["scientificValidation"]=="Unassessed"
          and doc["issues"]==[] and doc["reportedComplete"]==doc["observedRuns"]==3
          and doc["scheduled"]==len(doc["rows"])==4, "Expected the invented four-row fixture.")
    expected = [(298,42,"Recorded",5),(298,43,"Review flags",5),(350,42,"Incomplete diagnostics",1),
                (350,43,"Pending",None)]
    for i,(row,(temp,seed,status,late)) in enumerate(zip(doc["rows"],expected,strict=True)):
        check((row["temperature"],row["seed"],row["status"])==(temp,seed,status),"Wrong row identity.")
        if late is None:
            check(set(row)=={"temperature","seed","status"},"Unexpected observation for pending leg.")
        else:
            outcome=verify(doc,row,i)
            check(outcome["late"]==late and outcome["samples"]==3 and outcome["flagsAvailable"]
                  and bool(outcome["flags"])==(i>0),"Missing records or warnings.")
            check("migration" not in decode(row["screenRecord"])["traces"],"Extra trace in index.")
        print(f"{temp} K  seed {seed}  {status}")


if __name__=="__main__":
    main()
