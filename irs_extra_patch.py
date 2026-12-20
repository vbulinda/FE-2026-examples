"""Make run_migori_scn_extra.py from run_migori_scn.py. The original is not changed.
Run in ~/FE-2026-examples:  python irs_extra_patch.py
Adds env IRS_EXTRA = "day:coverage,day:coverage": extra IRS rounds after the table/IRS_REAL rounds, using the killing effect (IRS_KILL or table),
full-effect duration (last IRS_DAYS_LIST value, else IRS_DAYS, else table), decay and repelling values of the last existing round.
With IRS_EXTRA unset the campaign is identical to the original script. Skipped when SCENARIO is no_irs or no_irs_itn17 (inside the same if-block)."""
import py_compile
f = "run_migori_scn.py"; t = open(f).read()
anchor = '    else:\n        print("NOTE: no IRS.json found: this run has NO IRS.")'
assert t.count(anchor) == 1, "anchor not unique"
assert "IRS_EXTRA" not in t, "already patched"
block = '''        # ---- extra IRS rounds (irs_extra_patch.py). Off unless IRS_EXTRA is set ----
        _last = n_df.iloc[len(n_df) - 1]
        for _item in [x for x in os.environ.get("IRS_EXTRA", "").split(",") if x]:
            _d, _c = _item.split(":"); _sd = int(_d); _cov = float(_c)
            _dur = IRS_DAYS_LIST[-1] if IRS_DAYS_LIST else int(IRS_DAYS or _last["kill_duration"])
            print(f"IRS EXTRA node {NODE}: start_day {_sd}, coverage {_cov}, full-effect days {_dur}, kill effect {IRS_KILL or float(_last['kill_effect'])}")
            irs.add_scheduled_irs_housing_modification(
                camp, node_ids=[NODE], start_day=_sd, demographic_coverage=_cov,
                killing_initial_effect=(IRS_KILL or float(_last["kill_effect"])), killing_box_duration=_dur,
                killing_decay_time_constant=int(_last["kill_decay"]),
                repelling_initial_effect=float(_last["repel_effect"]), repelling_box_duration=int(_last["repel_duration"]),
                repelling_decay_time_constant=int(_last["repel_decay"]))
'''
t = t.replace(anchor, block + anchor)
open("run_migori_scn_extra.py", "w").write(t)
py_compile.compile("run_migori_scn_extra.py", doraise=True)
print("run_migori_scn_extra.py written and compiles")