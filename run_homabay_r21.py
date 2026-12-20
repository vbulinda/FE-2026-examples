"""
run_homabay_pickup.py - Homa Bay (node 4) pickup, 6,144 days (2010 to 31 Oct 2026),
real NASA POWER weather, burn-in v2 (baseline case management + importation).
Env: BURNIN_ID (required), MIX, G_MULT, ARA_MULT, FUN_MULT (must equal the burn-in values), TAG,
IRS_ROUNDS ("day:coverage:full_effect_days,..."; empty = no IRS), IRS_KILL (required when IRS_ROUNDS is set),
IMPORT, NET_EXTRA, NET_2017, NET_LATE, ITN_KAPPA, ITN_LAMBDA, NET_TAG, SCENARIO.
Run: BURNIN_ID=<id> MIX=A python run_homabay_pickup.py
"""
import os, sys, json, pathlib
from functools import partial
import pandas as pd
from idmtools.builders import SimulationBuilder
from idmtools.core.platform_factory import Platform
from idmtools.entities.experiment import Experiment
from emodpy.emod_task import EMODTask
import emod_api.campaign as camp
import emodpy_malaria.demographics.MalariaDemographics as Demographics
import emod_api.demographics.PreDefinedDistributions as Distributions
import emodpy_malaria.interventions.treatment_seeking as cm
import emodpy_malaria.interventions.usage_dependent_bednet as itn
import emodpy_malaria.interventions.irs as irs
from emodpy_malaria.reporters.builtin import *
import manifest
sys.path.append(os.getcwd())
from utils_slurm import build_burnin_df

# ---------------- settings ----------------
NODE = 4
BURNIN_EXP_IDS = [v for v in os.environ.get("BURNIN_ID", "").split(",") if v]
if not BURNIN_EXP_IDS:
    raise SystemExit("Set BURNIN_ID=<burn-in experiment id>")
NET_TAG = os.environ.get("NET_TAG", "base")
SERIALIZE_YEARS = 50
SIM_DAYS = 6144   # 1 Jan 2010 to 31 Oct 2026; equals the climate days
TEST_POP = 5000
MIX = os.environ.get("MIX", "A")
G_MULT = float(os.environ.get("G_MULT", "1"))
ARA_MULT = float(os.environ.get("ARA_MULT", "0.125"))
FUN_MULT = float(os.environ.get("FUN_MULT", "1"))
TAG = os.environ.get("TAG", "base")
IRS_ROUNDS = [r for r in os.environ.get("IRS_ROUNDS", "").split(",") if r]
IRS_2017_COVERAGE = float(os.environ.get("IRS_COV", "0.81"))   # coverage used for every IRS round when IRS_REAL=1
EXPECTED_STATES = int(os.environ.get("EXPECTED_STATES", "52"))
XTLH_LIST = [float(v) for v in os.environ.get("XTLH_LIST", "").split(",") if v]
SCENARIO = os.environ.get("SCENARIO", "full")   # full, no_irs, no_itn17, no_irs_itn17
IRS_REAL = os.environ.get("IRS_REAL", "") == "1"   # 1 = IRS rounds 2017, 2018, 2019 all at IRS_2017_COVERAGE
IRS_COVS = [float(x) for x in os.environ.get("IRS_COVS", "").split(",") if x]   # per-round coverage (overrides IRS_COV)
IRS_DAYS_LIST = [int(x) for x in os.environ.get("IRS_DAYS_LIST", "").split(",") if x]   # per-round full-effect days (overrides IRS_DAYS)
IRS_KILL = float(os.environ.get("IRS_KILL", "0"))   # 0 = table kill_effect (0.8); else this killing_initial_effect for all rounds
IRS_DAYS = int(os.environ.get("IRS_DAYS", "0"))   # 0 = table value (300 days of full killing effect); else override, e.g. 150
IMPORT_PER_MONTH = int(os.environ.get("IMPORT", "1"))   # infections imported into the node every 30 days (0 = closed node)
SUBSET = os.environ.get("SUBSET", "") == "1"   # 1 = xTLH 8.9797 and 16.0, seeds 0 and 1 only
ID_REF = "LAKE_VICTORIA"
CLIMATE_DIR = os.path.join("climate", "LAKE_HOMABAY_NASA", "2010001-2026304")
NODES_FILE = os.path.join(manifest.input_dir, "demographics", "lake_nodes_homabay.csv")
INTERV_DIR = os.path.join(manifest.input_dir, "interventions")
SPECIES = ["gambiae", "arabiensis", "funestus"]
EVENTS_TO_RECORD = ["Received_Treatment", "Bednet_Got_New_One", "Bednet_Using", "Bednet_Discarded"]
FILES = {"air": "dtk_15arcmin_air_temperature_daily", "land": "dtk_15arcmin_land_temperature_daily",
         "rh": "dtk_15arcmin_relative_humidity_daily", "rain": "dtk_15arcmin_rainfall_daily"}
CHANNELS = ["Population", "PCR_Parasite_Prevalence", "Blood_Smear_Parasite_Prevalence", "New_Clinical_Cases"]
# ------------------------------------------


def set_param_fn(config):
    import emodpy_malaria.malaria_config as conf
    config = conf.set_team_defaults(config, manifest)
    config.parameters.Climate_Model = "CLIMATE_BY_DATA"
    config.parameters.Enable_Default_Reporting = 1
    config.parameters.Air_Temperature_Filename = os.path.join(CLIMATE_DIR, FILES["air"] + ".bin")
    config.parameters.Land_Temperature_Filename = os.path.join(CLIMATE_DIR, FILES["land"] + ".bin")
    config.parameters.Rainfall_Filename = os.path.join(CLIMATE_DIR, FILES["rain"] + ".bin")
    config.parameters.Relative_Humidity_Filename = os.path.join(CLIMATE_DIR, FILES["rh"] + ".bin")
    conf.add_species(config, manifest, SPECIES)
    conf.set_max_larval_capacity(config, "gambiae", "WATER_VEGETATION", int(20000000 * G_MULT))
    conf.set_max_larval_capacity(config, "arabiensis", "TEMPORARY_RAINFALL", int(800000000 * ARA_MULT))
    conf.set_max_larval_capacity(config, "arabiensis", "CONSTANT", int(80000000 * ARA_MULT))
    conf.set_max_larval_capacity(config, "funestus", "TEMPORARY_RAINFALL", int(800000000 * FUN_MULT))
    conf.set_max_larval_capacity(config, "funestus", "CONSTANT", int(80000000 * FUN_MULT))
    config.parameters.Simulation_Duration = SIM_DAYS
    config.parameters.Custom_Individual_Events = EVENTS_TO_RECORD
    config.parameters.Serialized_Population_Reading_Type = "READ"
    config.parameters.Serialization_Mask_Node_Read = 0
    config.parameters.Serialization_Time_Steps = [SERIALIZE_YEARS * 365]
    return config


def fix_property_restrictions(obj):
    keys = ("Node_Property_Restrictions", "Property_Restrictions", "Property_Restrictions_Within_Node")
    if isinstance(obj, dict):
        for key, value in list(obj.items()):
            if key in keys:
                if not isinstance(value, list):
                    obj[key] = []
            else:
                fix_property_restrictions(value)
    elif isinstance(obj, list):
        for item in obj:
            fix_property_restrictions(item)


def _num(v):
    if isinstance(v, str) and v.upper().startswith("PLACEHOLDER_"):
        if not getattr(_num, "warned", False):
            print("WARNING: PLACEHOLDER values are used for ITN discard. Replace with cited values.")
            _num.warned = True
        return float(v.split("_", 1)[1])
    return float(v)


def _node3(df, name):
    """Keep only the Migori rows. A table with no node 3 rows is an error, not a silent empty run."""
    out = df[df["node_id"].astype(int) == NODE].reset_index(drop=True)
    if out.empty:
        raise SystemExit(f"{name} has no rows for node_id {NODE}")
    print(f"{name}: {len(out)} rows for node {NODE}")
    return out


def build_camp():
    camp.set_schema(manifest.schema_file)
    # ---- case management ----
    cm_all = _node3(pd.read_csv(os.path.join(INTERV_DIR, "case_management_v2.csv")), "case_management_v2.csv")
    n_df = cm_all[cm_all["phase"] == "pickup"].reset_index(drop=True)
    ext = []
    for y in range(2021, 2027):   # 2020 rows carried forward
        rows = n_df[n_df["year"] == 2020].copy()
        rows["year"] = y
        rows["start_day"] = (y - 2010) * 365 + 1
        ext.append(rows)
    n_df = pd.concat([n_df] + ext, ignore_index=True)
    for year in n_df["year"].unique():
        sub = n_df[n_df["year"] == year].reset_index(drop=True)
        targets = [{"trigger": str(sub["trigger"][r]), "coverage": float(sub["coverage"][r]),
                    "agemin": float(sub["age_min"][r]), "agemax": float(sub["age_max"][r]),
                    "rate": float(sub["rate"][r])} for r in range(len(sub))]
        cm.add_treatment_seeking(camp, node_ids=[NODE], start_day=int(sub["start_day"][0]),
                                 duration=int(sub["duration"][0]), drug=["Artemether", "Lumefantrine"],
                                 targets=targets, broadcast_event_name="Received_Treatment")
    # ---- ITN ----
    itn_all = _node3(pd.read_csv(os.path.join(INTERV_DIR, "ITN_v8.csv")), "ITN_v8.csv")
    itn_age = pd.read_csv(os.path.join(INTERV_DIR, "ITN_age.csv"))
    season_path = os.path.join(INTERV_DIR, "ITN_season.csv")
    if os.path.exists(season_path):
        sdf = pd.read_csv(season_path)
        seasonal = {"Times": list(sdf["season_time"]), "Values": list(sdf["season_usage"])}
    else:
        print("NOTE: ITN_season.csv not found; using flat seasonal usage.")
        seasonal = {"Times": [0, 365], "Values": [1.0, 1.0]}
    n_df = itn_all[itn_all["phase"] == "pickup"].reset_index(drop=True)
    base = n_df[n_df["year"] == 2017].iloc[[0]]
    cov0 = float(base["coverage"].iloc[0])
    n_df.loc[n_df["year"] == 2017, "start_day"] = int(os.environ.get("NET_2017", "2661"))
    NET_EXTRA = [int(v) for v in os.environ.get("NET_EXTRA", "").split(",") if v]
    late = [] if os.environ.get("NET_LATE", "1") == "0" else [(2021, 4180), (2024, int(os.environ.get("NET_2024", "5066")))]
    for y, sd in late + [(2010 + v // 365, v) for v in NET_EXTRA]:
        n_df = pd.concat([n_df, base.assign(year=y, start_day=sd, coverage=cov0)],
                         ignore_index=True)
    print("ITN rounds (year, start_day, coverage):")
    print(n_df[["year", "start_day", "coverage"]].to_string())
    for year in n_df["year"].unique():
        sub = n_df[n_df["year"] == year].reset_index(drop=True)
        if str(year) in os.environ.get("NET_SKIP", "").split(","):
            continue
        yrs = [y for y in itn_age["year"].unique() if y <= year] or [int(itn_age["year"].min())]
        age_y = itn_age[itn_age["year"] == max(yrs)]
        if "node_id" in itn_age.columns:
            age_y = age_y[age_y["node_id"] == NODE]
        discard = {"Expiration_Period_Distribution": "WEIBULL_DISTRIBUTION",
                   "Expiration_Period_Kappa": float(os.environ.get("ITN_KAPPA", "2")),
                   "Expiration_Period_Lambda": float(os.environ.get("ITN_LAMBDA", "1254"))}
        print("ITN discard", year, discard)
        itn.add_scheduled_usage_dependent_bednet(
            camp, node_ids=[NODE], intervention_name="UsageDependentBednet",
            start_day=int(sub["start_day"][0]), demographic_coverage=float(sub["coverage"][0]),
            killing_initial_effect=_num(sub["kill_effect"][0]),
            killing_decay_time_constant=int(_num(sub["kill_decay"][0])),
            blocking_initial_effect=_num(sub["block_effect"][0]),
            blocking_decay_time_constant=int(_num(sub["block_decay"][0])),
            age_dependence={"Times": list(age_y["age"]), "Values": list(age_y["age_usage"])},
            seasonal_dependence=seasonal, discard_config=discard)
    # ---- IRS: rounds come from IRS_ROUNDS ("day:coverage:full_effect_days"); the unsourced IRS.json day/coverage are not used ----
    irs_path = os.path.join(INTERV_DIR, "IRS.json")
    if IRS_ROUNDS and SCENARIO not in ("no_irs", "no_irs_itn17"):
        assert IRS_KILL > 0, "set IRS_KILL (killing_initial_effect) when IRS_ROUNDS is set"
        with open(irs_path) as f:
            tmpl = _node3(pd.DataFrame(json.load(f)), "IRS.json (template for decay/repel values only)")
        tmpl = tmpl[tmpl["phase"] == "pickup"].reset_index(drop=True).iloc[0]
        for item in IRS_ROUNDS:
            sd, cov, dur = item.split(":")
            sd = int(sd); cov = float(cov); dur = int(dur)
            print(f"IRS node {NODE}: start_day {sd}, coverage {cov}, full-effect days {dur}, kill effect {IRS_KILL}, kill decay {int(tmpl['kill_decay'])}")
            irs.add_scheduled_irs_housing_modification(
                camp, node_ids=[NODE], start_day=sd, demographic_coverage=cov,
                killing_initial_effect=IRS_KILL, killing_box_duration=dur,
                killing_decay_time_constant=int(tmpl["kill_decay"]),
                repelling_initial_effect=float(tmpl["repel_effect"]), repelling_box_duration=int(tmpl["repel_duration"]),
                repelling_decay_time_constant=int(tmpl["repel_decay"]))
    else:
        print("NOTE: this run has NO IRS (IRS_ROUNDS empty or SCENARIO without IRS).")
    if IMPORT_PER_MONTH > 0:   # imported infections: N people infected every 30 days, immunity respected
        from emodpy_malaria.interventions.outbreak import add_outbreak_individual
        add_outbreak_individual(camp, start_day=1, target_num_individuals=IMPORT_PER_MONTH, node_ids=[NODE],
                                repetitions=SIM_DAYS // 30, timesteps_between_repetitions=30, ignore_immunity=False)
        print(f"IMPORTATION: {IMPORT_PER_MONTH} infections every 30 days into node {NODE}")
    # ---- R21 vaccine (r21_patch.py). Off unless R21=1. All values from environment, defaults below. ----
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
            add_scheduled_vaccine(camp, start_day=_s, demographic_coverage=_cov, target_age_min=150/365.0, target_age_max=1095/365.0, **_kw)
            add_scheduled_vaccine(camp, start_day=_s + 365, demographic_coverage=_cov, target_age_min=515/365.0, target_age_max=1460/365.0, **_kw)
        # routine: births after start; series complete at 7 months (day 210), 4th dose 12 months later (day 575)
        add_triggered_vaccine(camp, start_day=_s, trigger_condition_list=["Births"], delay_period_constant=210,
                              demographic_coverage=_cov, repetitions=1, **_kw)
        add_triggered_vaccine(camp, start_day=_s, trigger_condition_list=["Births"], delay_period_constant=575,
                              demographic_coverage=_cov, repetitions=1, **_kw)
    fix_property_restrictions(camp.campaign_dict)
    return camp


def update_serialize_parameters(simulation, df, x: int):
    path = df["serialized_file_path"][x]
    xTLH = float(df["x_Temporary_Larval_Habitat"][x])
    seed = int(df["Run_Number"][x])
    simulation.task.set_parameter("Serialized_Population_Filenames", df["Serialized_Population_Filenames"][x])
    simulation.task.set_parameter("Serialized_Population_Path", os.path.join(path, "output"))
    simulation.task.set_parameter("x_Temporary_Larval_Habitat", xTLH)
    simulation.task.set_parameter("Run_Number", seed)
    return {"xTLH": xTLH, "Run_Number": seed}


def build_demog():
    nodes = pd.read_csv(NODES_FILE)
    nodes["pop"] = TEST_POP
    nodes.to_csv("lake_nodes_homabay_test.csv", index=False)
    demog = Demographics.from_csv(input_file="lake_nodes_homabay_test.csv", id_ref=ID_REF,
                                  init_prev=0.01, include_biting_heterogeneity=True)
    demog.SetEquilibriumVitalDynamics()
    demog.SetAgeDistribution(Distributions.AgeDistribution_SSAfrica)
    return demog


def general_sim(selected_platform):
    platform = Platform(selected_platform, job_directory=manifest.job_directory, partition=manifest.partition,
                        time="12:00:00", modules=[manifest.singularity_module],
                        max_running_jobs=manifest.max_running_jobs)
    task = EMODTask.from_default2(
        config_path="config.json", eradication_path=manifest.eradication_path,
        campaign_builder=build_camp, schema_path=manifest.schema_file,
        param_custom_cb=set_param_fn, ep4_custom_cb=None,
        demog_builder=build_demog, plugin_report=None)
    task.set_sif(manifest.SIF_PATH, platform)
    task.common_assets.add_directory(os.path.join(manifest.input_dir, "climate"), relative_path="climate")
    need = [os.path.join(INTERV_DIR, n) for n in ("case_management_v2.csv", "ITN_v8.csv", "ITN_age.csv")]
    miss = [p for p in need if not os.path.exists(p)]
    if miss:
        raise SystemExit("Missing intervention files:\n  " + "\n  ".join(miss))
    parts = [build_burnin_df(i, platform, SERIALIZE_YEARS * 365) for i in BURNIN_EXP_IDS]
    burnin_df = pd.concat(parts, ignore_index=True)
    has = [all(os.path.exists(os.path.join(burnin_df["serialized_file_path"][i], "output", fn))
               for fn in burnin_df["Serialized_Population_Filenames"][i]) for i in burnin_df.index]
    burnin_df = burnin_df[has].copy()
    burnin_df["x_Temporary_Larval_Habitat"] = burnin_df["x_Temporary_Larval_Habitat"].astype(float).round(4)
    burnin_df = burnin_df.drop_duplicates(subset=["x_Temporary_Larval_Habitat", "Run_Number"]).reset_index(drop=True)
    if XTLH_LIST:
        burnin_df = burnin_df[burnin_df["x_Temporary_Larval_Habitat"].isin(XTLH_LIST)].reset_index(drop=True)
    if os.environ.get("XSEL"): burnin_df = burnin_df[burnin_df["x_Temporary_Larval_Habitat"].isin([round(float(v), 4) for v in os.environ["XSEL"].split(",")])].reset_index(drop=True)
    if len(burnin_df) != EXPECTED_STATES:
        raise SystemExit(f"Expected {EXPECTED_STATES} burn-in states, found {len(burnin_df)}. Stopping.")
    if SUBSET:
        burnin_df = burnin_df[burnin_df["x_Temporary_Larval_Habitat"].isin([8.9797, 16.0]) & burnin_df["Run_Number"].isin([0, 1])].reset_index(drop=True)
    print("MIX:", MIX, G_MULT, ARA_MULT, FUN_MULT, "| TAG:", TAG, "| SCENARIO:", SCENARIO, "| IRS_ROUNDS:", IRS_ROUNDS, "| IMPORT per 30 days:", IMPORT_PER_MONTH, "| subset:", SUBSET)
    print("Burn-in simulations found:", len(burnin_df))
    print(burnin_df[["simid", "Run_Number", "x_Temporary_Larval_Habitat", "Serialized_Population_Filenames"]].head())
    builder = SimulationBuilder()
    builder.add_sweep_definition(partial(update_serialize_parameters, df=burnin_df), range(len(burnin_df.index)))
    end_day = SIM_DAYS
    add_report_event_counter(task, manifest, start_day=1, end_day=end_day, node_ids=[NODE],
                             min_age_years=0, max_age_years=100, event_trigger_list=EVENTS_TO_RECORD,
                             filename_suffix="node_" + str(NODE))
    add_malaria_summary_report(task, manifest, start_day=1, end_day=end_day, reporting_interval=30,
                               age_bins=[0.25, 5, 115], max_number_reports=SIM_DAYS // 30 + 2,
                               filename_suffix="monthly", pretty_format=True)
    add_spatial_report_malaria_filtered(task, manifest, start_day=1, end_day=end_day, reporting_interval=1,
                                        node_ids=None, min_age_years=0.25, max_age_years=100,
                                        spatial_output_channels=CHANNELS, filename_suffix="all_ages")
    add_spatial_report_malaria_filtered(task, manifest, start_day=1, end_day=end_day, reporting_interval=1,
                                        node_ids=None, min_age_years=0.5, max_age_years=5,
                                        spatial_output_channels=CHANNELS, filename_suffix="children")
    add_report_vector_stats(task, manifest, species_list=SPECIES, stratify_by_species=True)
    experiment = Experiment.from_builder(builder, task, name=f"{os.getlogin()}_LAKE_HOMABAY_pickup_{MIX}_{TAG}")
    experiment.run(wait_until_done=False, platform=platform)
    print("\n=== HOMA BAY PICKUP SUBMITTED ===")
    print("Pickup ID:", experiment.uid)


if __name__ == "__main__":
    import emod_malaria.bootstrap as dtk
    dtk.setup(pathlib.Path(manifest.eradication_path).parent)
    os.chmod(manifest.eradication_path, 0o755)
    general_sim("SLURM_LOCAL")
