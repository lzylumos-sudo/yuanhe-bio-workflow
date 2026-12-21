# Independent handoff

An independent custodian controls the raw data, the label commitment and
the unsealing capability outside the development account. A directory on the
same account cannot establish independent custody. Do not give the scoring
process access to raw downloads, queries, assay IDs, outcomes or keys.

1. Independently check exposure history and confirm the three frozen target
   accessions, assay eligibility, source hashes, original measurement provenance,
   parent deduplication and series exclusions in 84404f0. Exclude every exposed
   development parent and reserve series. Stop before scoring on a failed gate.
2. Generate independent random 128-bit opaque IDs. Keep the ID map and labels
   offline. Commit the encrypted label package digest and admission audit digest
   for each panel. Obtain the policy and development inventory commitments from
   their frozen release. Use separate signed receipts under custodian control.
3. Transfer only handoff.json and one ACCESSION.csv per panel, with blind_id
   and smiles. The JSON has policy and development SHA-256 strings and panels,
   a list of three objects with accession, inputs (CSV digest), sealed (encrypted
   package digest), admission (audit digest). Publish the manifest digest through
   the independent channel before running verify_handoff in zvss.custody.
4. Verify the complete receptor package independently. Keep the score runner
   offline. Commit the input, source and prediction hashes before the custodian
   performs one evaluation. Record consumption outside the scoring account.
   Return the full results, including negative controls and failures.

The verifier checks transport format and commitments only. It does not attest
to the custodian, chemical independence, prior exposure or one-time execution.
The current study has no signed custody receipt. Never use test fixtures as
admission evidence.
