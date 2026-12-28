# The BBB lab exercise

Open **Validation → Data & evidence → BBB lab exercise**. The controls use eight invented cases in four groups. Neither prediction model runs. The primary stays 0.24. You can try the exercise without opening a project. The separate [PI discussion brief](lab-pilot.html) describes a proposed pilot using invented cases.

## Count each change

Start with **Mixed calls → Known negatives**. Each row is the 0.24 primary decision. Each column is the 0.25 candidate decision. Select a count for its meaning and any reason for deferral. Clear the selection or switch classes to start again.

| Primary to candidate | Known negatives | Interpretation |
|---|---:|---|
| Positive to negative | 1 | Corrected false positive |
| Positive to deferred | 1 | No longer called, outcome unresolved by the candidate |
| Negative to positive | 1 | New false positive |
| Deferred to deferred | 1 | Neither rule made a call |

Two false positives out of four became one out of four. One correction and one new error cancel. Deferring a previous error accounts for the net decrease. Only two of the four negatives still received a call. With **Candidate defers all**, zero false positives coincide with zero coverage and undefined precision. Check **Known positives** for missed positives and **Both classes and score availability** for how withholding a call changes the denominator.

**Copy lab exercise** copies the selected class matrix, scenario, build details and a prompt for a colleague. **Export exercise** saves both invented scenarios and the selection as JSON. The fixed positive cutoff is 0.70 for both. The cutoff on BBB development affects only its historical display. All lab data are invented. A synthetic result is never an accuracy estimate for your compounds.

## Who can help

A lab mate can check the arithmetic independently and report ambiguous wording, counts or steps with the build ID. For a later experimental assessment, ask an assay specialist to check endpoint definitions and a statistician to assess grouping, power and the governing sensitivity denominator before disclosure. Document any involvement in model development and conflicts. An independent custodian outside development must be appointed in writing before access to external data, retain source rights and hidden labels and hold both prediction commitments before revealing outcomes. The [protocol](bbb-026-protocol.md) specifies the full requirements.

The developer cannot assign the formal reviewer. A separate controller performs its own checks and automatically assigns a fresh reviewer. Release and scientific promotion remain on hold. No formal release is planned for this exercise.

Keep this pilot to public or invented examples. Talk with your PI about institutional approval and isolated storage before handling confidential chemistry. The development app and checkout are outside that scope. See [information boundaries](validation.md#information-boundary) and [reproduction instructions](bbb-rehearsal.md).
