"""Make R21 copies of the three county scenario scripts. Originals are not changed.
Run in ~/FE-2026-examples:  python r21_patch.py
R21 stays OFF unless R21=1 is set, so a patched script with R21 unset gives the same campaign as the original."""
import re, py_compile
SRC = {"bungoma": "run_bungoma_scenario.py", "homabay": "run_homabay_scn.py", "migori": "run_migori_scn.py"}
BLOCK = '''    # ---- R21 vaccine (r21_patch.py). Off unless R21=1. All values from environment, defaults below. ----
    if os.environ.get("R21", "") == "1":
        from emodpy_malaria.interventions.vaccine import add_scheduled_vaccine, add_triggered_vaccine
        _s = int(os.environ.get("R21_START", "4748"))          # 1 Jan 2023 (day 0 = 1 Jan 2010)
        _cov = float(os.environ.get("R21_COV", "0.7"))         # coverage SCENARIO (assumption)
        _eff = float(os.environ.get("R21_EFF", "0.68"))        # Datoo et al. Lancet 2024, standard sites, 12-month efficacy
        _box = int(os.environ.get("R21_BOX", "365"))           # days of full effect (12-month trial window)
        _dec = float(os.environ.get("R21_DECAY", "100"))       # waning time constant after the box (assumption; EMOD default)
        _catch = os.environ.get("R21_CATCHUP", "1") == "1"     # vaccinate children 5-36 months at start
        _kw = dict(node_ids=[NODE], vaccine_type="AcquisitionBlocking", vaccine_take=1.0, vaccine_initial_effect=_eff,
                   vaccine_box_duration=_box, vaccine_decay_time_constant=_dec, intervention_name="R21")
        print(f"R21 ON: start {_s}, coverage {_cov}, efficacy {_eff}, box {_box}, decay {_dec}, catch-up {_catch}, node {NODE}")
        if _catch:   # children aged 5-36 months on the start day: series treated as complete on that day; dose 4 one year later
            add_scheduled_vaccine(camp, start_day=_s, demographic_coverage=_cov, target_age_min=150, target_age_max=1095, **_kw)
            add_scheduled_vaccine(camp, start_day=_s + 365, demographic_coverage=_cov, target_age_min=515, target_age_max=1460, **_kw)
        # routine: births after start; series complete at 7 months (day 210), 4th dose 12 months later (day 575)
        add_triggered_vaccine(camp, start_day=_s, trigger_condition_list=["Births"], delay_period_constant=210,
                              demographic_coverage=_cov, repetitions=1, **_kw)
        add_triggered_vaccine(camp, start_day=_s, trigger_condition_list=["Births"], delay_period_constant=575,
                              demographic_coverage=_cov, repetitions=1, **_kw)
'''
for c, f in SRC.items():
    t = open(f).read()
    assert "R21 vaccine (r21_patch.py)" not in t, f + " already patched"
    assert "NODE" in t and "fix_property_restrictions(camp.campaign_dict)" in t, f + ": expected anchors missing"
    assert t.count("    fix_property_restrictions(camp.campaign_dict)") == 1, f + ": anchor not unique"
    t = t.replace("    fix_property_restrictions(camp.campaign_dict)", BLOCK + "    fix_property_restrictions(camp.campaign_dict)")
    out = f"run_{c}_r21.py"
    open(out, "w").write(t)
    py_compile.compile(out, doraise=True)
    print(out, "written;", "SCEN_TAG in experiment name:", "SCEN_TAG" in t)
    for l in t.splitlines():
        if "from_builder" in l: print("   ", l.strip()[:230])
