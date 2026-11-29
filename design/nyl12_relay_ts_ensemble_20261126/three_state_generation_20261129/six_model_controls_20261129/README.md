# Six unlaunched native upstream/server modelling controls

Actual prepared inputs:6 YAML files in `inputs/`; one command manifest percase in `commands/`;3freshquery-only native inputs in `msa_queries/`; source-pinned `fresh_server_msa_request.json` and `msa_command.json`. No MSA/network, predictor or Amber call was made. Launch is explicitly unreleased.

Controls are WT, currentcampaignrelay20261129_22 (later-shoulderparent,101substitutions), andrelay20261129_04 (actualmaximum-binparent,104substitutions). The designpair differs at68of328canonicalprotomerpositions. Both retain101protectedpositions andfour-copyties; theseare modellingcontrols, notexperimentalnominees. Fullsourcepool+hashesandcanonical328sequence/alpha232/beta96lineage are inconfig.json.

Each input has8matureprotein chains and4unguidedzwitPA6L4 molecules, no templates/contacts. Commands preserve officialupstreamBoltz2.2.1 runtime/checkpoint/sourcepins; step_scale1.5,use_potentials,no_kernels,3recycles,200steps,1sample,fullPAE/PDE. Fresh matched seeds2026113001/02 use separate outputdirectories.

Fresh native server MSAs must be fetched once for each distinctsequence fromitsownmaturealpha/betaqueries. Preparedsixinputs referenceonlynewcandidate-specificCSVpaths; no historicalWTMSA reused. The exactMSApreparationcommand ismsa_command.json. It invokes unchangedqualifiedprepare_native_msas.py, validatesqueryidentity/alignedlength/depth/pairkeys, and createsreadyreceipt. Then runprojectPython source/input_adapter.py --check-msa. This failsexplicitlynowbecauseMSAs are notfetched. Predictionargvsare fullyspecified butmustremainhelduntilfreshMSAacceptance andleadlaunch/resource release.

Postprediction adapter references are inconfig.json. Native assess_case.assess(config,receipt,provider,work) providescovalent/stereochemical/assembly/identityQC andall48positivephi evaluations. ipSAE2 usesqualified primaryipsae2_sidecar/config.json and scripts/prepare_boltz_ipsae2.py → verify_ipsae2_native_mapping.py → score_boltz_ipsae2.py withnewcase-specificconfiguration. Requirepositivephi targetsign+1 andapprovedreference.

HARDREMAININGGAP: historical design_followthrough.py explicitlyrestricts03/07andoldseeds; itis not directlyrunnablefornewIDs. A newcohort-nativeassessment/Amber/ipSAE2dispatch wrapper/configmustbequalifiedbeforeclaimingend-to-endrelaxationreadiness. Reuseexisting functions+releasedRESP/GAFF2ff19SBTIP3P150mMsalt/declaredprotonation, host-qualifiedAmberandshortrelativeenginepaths; do noteditcompletedoldcampaignorloosensequencechecks. NativephysicalQC precedesAmber; forceconvergence/chemicalretentionseparatefromexitstatus; reportall4sitesbestamidepositivephi+ipSAE2. Noheavyfollowthroughlaunch.

Thirteenoffline tests andRuff pass; coverageisretainedincoverage.json. Testscoverprotectedtiedqueries,4substrates,forbiddenWTMSAreuse/templates,exactflags,seeds,sourcepayloadlineage,andpositivefreshMSAqueryfixtures. ValidationJSON records scientificlimits; PLMranksarenotDeltaDeltaG/activityproof.

Latest lead execution conditions restrict future runs to one idle Violet GPU0, nice15/two CPU threads, at most3h permodel, global24h plusfinite12h resourcewait. PreparedcommandhardwareallocationsnowallpointtoGPU0. Conditionalheavylaunchapprovaldoesnotremove thefixed-ID execution/QCdispatch qualificationgap; seeexecution_readiness.json. NoMSAserver,BoltzorAmberwascalled.

## Superseding qualified dispatcher; launch blocked by automatic review

New isolated source/dispatch_controls.py passed18 focused tests with82% combined new-code coverage and80% dispatcher coverage. Actual accepted legacy WT native coordinates passed unchanged QC(all48); a mutant query mismatch was rejected. execution_attempt01/release.json pins inputs, native/runtime/QC sources and weights. The dispatcher bounds3 fresh server queries and6 native models, GPU0/thread2/nice15, a first-fresh-WT QC gate,3h model process-tree timeout,24h global runtime and12h finite resource wait. No Amber or MD dispatch exists.

Automatic approval review REJECTED the proposed launch before any command ran: sending WT+relay20261129_22/_04 mature protein queries to https://api.colabfold.com requires direct human approval for those payloads and destination. No external MSA request or new Boltz prediction started. release.approved_for_launch=false. Do not bypass through indirect execution. Native execution dispatch is now locally qualified; external disclosure approval is the launch block. Amber adapter qualification remains separately held.

## Local approval hold and reviewable launch

Root is awaiting a direct PI answer authorizing WT+relay20261129_22/_04 mature alpha/beta queries to https://api.colabfold.com and the six predictions. No launch or external request has occurred. execution_attempt01/LOCALapproval_hold.json retains approved_for_launch=false and the rejected action scope. Root must journal the trusted human approval and preserve the held release before enabling the execution release.

The exact single launch command, currently UNEXECUTED and blocked, is in execution_attempt01/reviewed_launch_command_HELD.txt. It invokes the existing tmux launcher, one GPU0 native-only dispatcher, nice15/thread2, whole-process-tree24h deadline, and pins the execution release/config/script. Running it while release approval is false fails before server submission. Do not bypass the hold or fabricate an approval receipt.

publication_allowlist.json explicitly lists nine code/test/reference modules and four nonsequence qualification artifacts for optional root staging. Do not stage the entire package. config.json, candidate YAMLs, MSA request/query payloads, raw generated sequences and sequence/substitution CSVs remain local pending separate disclosure/publication scope.

## Superseding direct PI approval received

The PI directly replied: “Approve MSA submission and six predictions.” The exact approved scope is WT+relay20261129_22/_04 mature alpha/beta queries to https://api.colabfold.com and six matched standard upstream/server predictions. execution_attempt01/human_approval_20261129.json records the forwarded trusted approval; release_before_human_approval.json and LOCALapproval_hold.json remain preserved. Execution release is now approved after every source/runtime/checkpoint pin passed revalidation. Amber, MD and public novel-sequence publication remain outside this approval. Actual job status follows execution_attempt01/job and per-case receipts.

## Superseding actual native startup: corrected attempt02

Current tmux is nyl12_controls6_upstream_attempt02_20261129. Attempt01 failed argparse before external requests because the required --request flag was omitted; its pinned source and all evidence remain unchanged. New execution_attempt02/source/dispatch_controls.py fixes only that flag and attempt paths. Actual native server progress is verified: WT completed; relay20261129_22 submitted/pending. Native preparer PID1114027 and dispatcher PID1114005 were observed. See execution_attempt02/startup_acceptance.json for nonsequence checkpoint proof. Six corrected-dispatch tests pass with81% coverage; actual CLI parser is exercised. No Amber or MD launch.
