* =============================================================================
* pgm_recycling_capital_model.gms
* Stronger dynamic MCP with explicit recycling capital,
* historical-scrap-supported above-ground stock, and a Hotelling-style
* depletion premium that feeds recycling investment.
* =============================================================================

$SET COMPLEXITY "MULTI"

* =============================================================================
* 1. SETS
* =============================================================================
Sets
    t           "Full timeline"                    / 1975 * 2090 /
    th(t)       "Historical period data-driven"    / 1975 * 2024 /
    tm(t)       "Simulation period endogenous"     / 2025 * 2090 /
    k           "Residence-time lags years"        / 1 * 35 /

    s           "End-use sectors"
                / auto, FETS, elec, jewel /

    pgm         "Platinum-group metals"
                / Pt, Pd, Rh, Ru, Ir, Os /

    active_s(s) "Active sectors toggled by COMPLEXITY switch"
;

$IF %COMPLEXITY% == "MULTI"  active_s(s) = yes;
$IF %COMPLEXITY% == "SINGLE" active_s('auto') = yes;

Alias (t, tp);
Alias (k, kp);

* =============================================================================
* 2. PARAMETERS
* =============================================================================

Scalar small "Small positive number for numerical stability" / 1e-6 /;
Scalar eps_dep "Reserve-depletion epsilon" / 1e-6 /;

* --- 2a. Weibull residence-time distribution parameters ----------------------
Parameter shape(s) "Weibull shape parameter dimensionless"
/ auto   4.0,
  FETS    2.0,
  elec   1.5,
  jewel  4.0 /;

Parameter scale(s) "Weibull scale parameter years"
/ auto  13.0,
  FETS   10.0,
  elec   7.0,
  jewel 20.0 /;

Parameter delta(s) "End-of-life collection / recovery rate"
/ auto  0.95,
  FETS   0.90,
  elec  0.70,
  jewel 0.99 /;

* --- 2b. Weibull discard density phi(s,k) -----------------------------------
Parameter phi(s,k) "Weibull discard coefficient, sums to delta(s) over k";

phi(s,k) = (shape(s) / scale(s))
         * (ord(k) / scale(s))**(shape(s) - 1)
         * exp(-(ord(k) / scale(s))**shape(s));

phi(s,k)$(sum(kp, phi(s,kp)) > 0) =
    phi(s,k) / sum(kp, phi(s,kp)) * delta(s);

* --- 2c. Historical demand data ---------------------------------------------
$call csv2gdx hist_demand_data.csv id=hist_demand fieldSep=comma useHeader=y index=1 colCount=5 values=2,3,4,5 output=hist_demand_data.gdx storeZero=y trace=3
$if errorlevel 1 $abort 'csv2gdx failed - check hist_demand_data.csv exists and is formatted correctly.'

Parameter hist_demand(t,s) "Historical PGM consumption [kilo-oz/yr]";
$gdxin hist_demand_data.gdx
$loaddc hist_demand
$gdxin

* --- 2d. Primary extraction parameters --------------------------------------
Parameter
    R0(pgm) "Initial proven reserve [kilo-oz]"
    / Pt 1295000, Pd 879420, Rh 184957, Ru 79267, Ir 26422, Os 11890 /

    gamma     "Reserve depletion exponent"               / 3.50 /
    COST_EXT0  "Baseline extraction cost AISC [USD/oz]"   / 950   /
;

Scalar R0_agg "Aggregate initial reserve [kilo-oz]";
R0_agg = sum(pgm, R0(pgm));

* --- 2e. Recycling cost and capital parameters -------------------------------
Parameter COST_RECY0(s) "Unit recycling cost at zero utilisation [USD/oz]"
/ auto  650,
  FETS   680,
  elec  720,
  jewel 900 /;

Parameter eta(s) "Congestion elasticity in recycling cost"
/ auto  0.60,
  FETS   0.60,
  elec  0.60,
  jewel 0.50 /;

Parameter learn_recy(s) "Capital-learning strength in recycling cost"
/ auto  0.25,
  FETS   0.25,
  elec  0.20,
  jewel 0.15 /;

Scalar
    dep_recy     "Depreciation rate of recycling infrastructure index" / 0.04 /
    KRECY0       "Initial recycling infrastructure index"              / 1.0  /
    inv_recy_min "Minimum recycling investment flow"                  / 8.0  /
    inv_recy_amp "Maximum recycling investment response"              / 120.0 /
    inv_recy_beta "Investment response steepness"                     / 0.003 /
    inv_spread0  "Price-cost spread threshold for investment"         / 180.0 /
;

* --- 2f. Demand parameters ---------------------------------------------------
Parameter
    alpha_d(s) "Base demand intercept [kilo-oz/yr]"
    / auto 7000, FETS 1500, elec 3700, jewel 1500 /

    beta_d(s) "Demand growth rate [kilo-oz/yr]"
    / auto 0.50, FETS 2.0, elec 1.0, jewel 0.5 /

    eps_d(s) "Own-price demand elasticity negative"
    / auto -0.3, FETS -0.5, elec -0.4, jewel -0.2 /
;

* --- 2g. Auto-sector structural decline parameters --------------------------
Scalar
    AUTO_ONSET    "Year EV displacement begins depressing auto PGM demand" / 2027 /
    AUTO_DECLINE  "Fractional demand drop per year after onset"             / 0.030 /
    AUTO_FLOOR    "Minimum fraction of base demand retained"                / 0.10  /
;

Parameter auto_cap(t) "Auto demand structural multiplier [0-1]";
auto_cap(t) = max(AUTO_FLOOR,
                  1 - max(0, (ord(t) - (AUTO_ONSET - 1975 + 1)) * AUTO_DECLINE));

* --- 2h. FETS deployment lag parameter ---------------------------------------
Scalar
    FETS_LAG       "Years after AUTO_ONSET before FETS demand scales up" / 4 /
    FETS_RAMP_TAU  "Logistic ramp time-constant (years)"                 / 6 /
;

Parameter FETS_ramp(t) "FETS demand scale-up multiplier [0-1]";
FETS_ramp(t) = 1 / (1 + exp(-(ord(t) - (AUTO_ONSET - 1975 + 1 + FETS_LAG)) / FETS_RAMP_TAU));

* --- 2i. Historical-above-ground scrap stock initialized from historical use-
Parameter
    scrap_hist_flow(s,t)         "Annual scrap inflow from historical cohorts only [kilo-oz/yr]"
    initial_above_ground_stock(s) "Pre-2025 above-ground scrap pool calibrated from 1975-2024 consumption [kilo-oz]"
;

scrap_hist_flow(active_s, tm(t)) =
    sum(k,
        phi(active_s,k) *
        sum(tp$(th(tp) and (ord(tp) = ord(t) - ord(k))),
            hist_demand(tp,active_s)
        )
    );

* Historical consumption only: proxy for the pre-2025 above-ground pool.
initial_above_ground_stock(active_s) =
    sum(k,
        phi(active_s,k) * sum(tp$th(tp), hist_demand(tp,active_s))
    );

* =============================================================================
* 3. VARIABLES
* =============================================================================
Positive Variables
    DEMAND(s,t)       "PGM consumption by sector and year [kilo-oz/yr]"
    SCRAP_STOCK(s,t)   "Above-ground scrap stock available for recycling [kilo-oz]"
    RECYCLE(s,t)       "Actual recycled PGM recovered from scrap [kilo-oz/yr]"
    EXTRACT(t)         "Primary mine extraction [kilo-oz/yr]"
    P(t)               "Market clearing PGM price [USD/oz]"
    CUM_EXTRACT(t)     "Cumulative primary extraction up to year t [kilo-oz]"
    K_RECY(t)          "Recycling infrastructure capital index"
    INV_RECY(t)        "Recycling investment flow"
    MU_RECY_CAP(s,t)   "Shadow value of available scrap constraint"
;

* =============================================================================
* 4. EQUATIONS
* =============================================================================
Equations
    eq_demand(s,t)       "Demand equation"
    eq_scrap_stock(s,t)  "Scrap stock recursion"
    eq_recycle_cap(s,t)  "Recycling cannot exceed available scrap"
    eq_market_clear(t)   "Market clearing condition"
    eq_extract_cost(t)   "Primary extraction zero-profit condition"
    eq_recycle_zp(s,t)   "Recycling zero-profit condition"
    eq_cum_extract(t)    "Cumulative extraction accounting"
    eq_recy_inv_rule(t)  "Recycling investment responds to scarcity premium"
    eq_recy_capacc(t)    "Recycling infrastructure accumulation"
;

Parameter demand_mult(s,t);
demand_mult(s,t) = 1;
demand_mult('auto',t) = auto_cap(t);
demand_mult('FETS',t)  = FETS_ramp(t);

* Demand only endogenous in simulation period.
eq_demand(s,t)$(tm(t) and active_s(s))..
    DEMAND(s,t) =E=
        (alpha_d(s) + beta_d(s) * (ord(t) - card(th)))
        * demand_mult(s,t)
        * (P(t) / COST_EXT0)**eps_d(s);

DEMAND.fx(s, th(t)) = hist_demand(t,s);
DEMAND.fx(s,t)$(tm(t) and not active_s(s)) = 0;

* Scrap stock recursion:
* stock(t) = stock(t-1) + historical scrap inflow + endogenous future scrap inflow - recycled amount
* The pre-2025 stock is initialized from historical consumption only.
eq_scrap_stock(active_s, tm(t))..
    SCRAP_STOCK(active_s,t) =E=
        SCRAP_STOCK(active_s,t-1)
        + scrap_hist_flow(active_s,t)
        + sum(k,
            phi(active_s,k) *
            sum(tp$(tm(tp) and (ord(tp) = ord(t) - ord(k))),
                DEMAND(active_s,tp)
            )
          )
        - RECYCLE(active_s,t);

* Historical periods are not simulated dynamically.
SCRAP_STOCK.fx(s, th(t)) = 0;
SCRAP_STOCK.fx(s,'2024') = initial_above_ground_stock(s);

* Recycling cannot exceed available scrap.
eq_recycle_cap(active_s, tm(t))..
    SCRAP_STOCK(active_s,t) - RECYCLE(active_s,t) =G= 0;

* Market clearing.
eq_market_clear(tm(t))..
    EXTRACT(t) + sum(active_s, RECYCLE(active_s,t))
    =E=
    sum(active_s, DEMAND(active_s,t));

* Primary extraction cost rises with depletion.
eq_extract_cost(tm(t))..
    COST_EXT0 * (1 - CUM_EXTRACT(t) / R0_agg + eps_dep)**(-gamma)
    - P(t) =G= 0;

* Recycling zero-profit with explicit capital-learning.
eq_recycle_zp(active_s, tm(t))..
    COST_RECY0(active_s)
    / (1 + learn_recy(active_s) * log(1 + K_RECY(t)))
    * (1 + (RECYCLE(active_s,t) / (SCRAP_STOCK(active_s,t) + small))**eta(active_s))
    + MU_RECY_CAP(active_s,t)
    - P(t) =G= 0;

* Cumulative extraction.
eq_cum_extract(tm(t))..
    CUM_EXTRACT(t) =E=
        CUM_EXTRACT(t-1) + EXTRACT(t);

CUM_EXTRACT.fx(th(t)) = 0;
CUM_EXTRACT.fx('2024') = 0;
CUM_EXTRACT.up(tm(t)) = R0_agg;

* Recycling investment responds to the primary scarcity premium
eq_recy_inv_rule(tm(t))..
    INV_RECY(t) =E=
        inv_recy_min
        + inv_recy_amp
          / (1 + exp(-inv_recy_beta * (
                P(t)
                - COST_EXT0 * (1 - CUM_EXTRACT(t) / R0_agg + eps_dep)**(-gamma)
                - inv_spread0
            )));

* Recycling infrastructure stock accumulation.
eq_recy_capacc(tm(t))..
    K_RECY(t) =E=
        (1 - dep_recy) * K_RECY(t-1)
        + INV_RECY(t);

K_RECY.fx(th(t)) = 0;
K_RECY.fx('2024') = KRECY0;
INV_RECY.fx(th(t)) = 0;

* =============================================================================
* 5. BOUNDS AND STARTING VALUES
* =============================================================================
P.lo(tm(t)) = 1e-3;
P.l(tm(t))  = COST_EXT0;

DEMAND.l('auto', tm(t)) =
    (alpha_d('auto') + beta_d('auto') * (ord(t) - card(th))) * auto_cap(t);

DEMAND.l('FETS', tm(t)) =
    (alpha_d('FETS') + beta_d('FETS') * (ord(t) - card(th))) * FETS_ramp(t);

DEMAND.l(active_s, tm(t))$(not sameas(active_s,'auto') and not sameas(active_s,'FETS')) =
    alpha_d(active_s) + beta_d(active_s) * (ord(t) - card(th));

SCRAP_STOCK.l(active_s, tm(t)) = initial_above_ground_stock(active_s);
RECYCLE.l(active_s, tm(t))     = 5;
EXTRACT.l(tm(t))               = sum(active_s, alpha_d(active_s));
K_RECY.l(tm(t))                = KRECY0;
INV_RECY.l(tm(t))              = inv_recy_min;
MU_RECY_CAP.l(active_s, tm(t)) = 0;

RECYCLE.fx(s,t)$(not active_s(s)) = 0;
MU_RECY_CAP.fx(s,t)$(not active_s(s)) = 0;

* =============================================================================
* 6. MCP MODEL DECLARATION AND SOLVE
* =============================================================================
Model pgm_mfa_mcp /
    eq_demand.DEMAND,
    eq_scrap_stock.SCRAP_STOCK,
    eq_market_clear.P,
    eq_extract_cost.EXTRACT,
    eq_recycle_zp.RECYCLE,
    eq_recycle_cap.MU_RECY_CAP,
    eq_cum_extract.CUM_EXTRACT,
    eq_recy_inv_rule.INV_RECY,
    eq_recy_capacc.K_RECY
/;

Solve pgm_mfa_mcp using MCP;

* =============================================================================
* 7. REPORTING
* =============================================================================
Parameter
    rpt_primary(t)       "Primary (fresh) mine supply [kilo-oz/yr]"
    rpt_recycled(t)      "Total recycled PGM supply [kilo-oz/yr]"
    rpt_recycled_s(s,t)  "Recycled supply by sector [kilo-oz/yr]"
    rpt_recycle_share(t) "Recycled share of total supply [0,1]"
    rpt_price(t)         "Equilibrium PGM price [USD/oz]"
    rpt_scrap(s,t)       "Available scrap stock by sector [kilo-oz]"
    rpt_scrap_total(t)   "Total available scrap stock [kilo-oz]"
    rpt_cum_depl(t)      "Reserve depletion fraction [0,1]"
    rpt_rent(t)          "Implied Hotelling scarcity rent [USD/oz]"
    rpt_krecy(t)         "Recycling infrastructure capital index"
    rpt_inv_recy(t)      "Recycling investment flow"
    rpt_mc_ext(t)        "Primary extraction marginal cost [USD/oz]"
;

rpt_primary(t)      = EXTRACT.l(t);
rpt_recycled_s(s,t)  = RECYCLE.l(s,t);
rpt_recycled(t)      = sum(active_s, RECYCLE.l(active_s,t));
rpt_recycle_share(t) = rpt_recycled(t) / (rpt_primary(t) + rpt_recycled(t) + small);
rpt_price(t)         = P.l(t);
rpt_scrap(s,t)       = SCRAP_STOCK.l(s,t);
rpt_scrap_total(t)   = sum(active_s, SCRAP_STOCK.l(active_s,t));
rpt_cum_depl(t)      = CUM_EXTRACT.l(t) / R0_agg;
rpt_mc_ext(t)        = COST_EXT0 * (1 - rpt_cum_depl(t) + eps_dep)**(-gamma);
rpt_rent(t)          = rpt_price(t) - rpt_mc_ext(t);
rpt_krecy(t)         = K_RECY.l(t);
rpt_inv_recy(t)      = INV_RECY.l(t);

Parameter
    rpt_auto_cap(t)   "Auto demand structural multiplier [fraction]"
    rpt_FETS_ramp(t)   "FETS logistic ramp multiplier [fraction]"
    rpt_net_auto(t)   "Net auto PGM flow: DEMAND-SCRAP_STOCK; diagnostic only"
    rpt_scissors(t)   "Scissors flag: 1 when auto scrap stock exceeds auto demand"
;

rpt_auto_cap(t) = auto_cap(t);
rpt_FETS_ramp(t)  = FETS_ramp(t);
rpt_net_auto(t)  = DEMAND.l('auto',t) - SCRAP_STOCK.l('auto',t);
rpt_scissors(t)  = 1$(SCRAP_STOCK.l('auto',t) > DEMAND.l('auto',t));

Display rpt_primary, rpt_recycled, rpt_recycle_share,
        rpt_price, rpt_rent, rpt_mc_ext, rpt_scrap, rpt_scrap_total,
        rpt_cum_depl, rpt_krecy, rpt_inv_recy,
        rpt_auto_cap, rpt_FETS_ramp, rpt_net_auto, rpt_scissors;

* Write results to GDX for downstream plotting.
Execute_unload "outputs/pgm_results.gdx",
    rpt_primary, rpt_recycled, rpt_recycled_s, rpt_recycle_share,
    rpt_price, rpt_rent, rpt_mc_ext, rpt_scrap, rpt_scrap_total,
    rpt_cum_depl, rpt_krecy, rpt_inv_recy,
    rpt_auto_cap, rpt_FETS_ramp, rpt_net_auto, rpt_scissors;

* Optional CSV export for easy plotting in Python.
file csv / "outputs/pgm_transition_results.csv" /;
put csv;
put 'year,primary,recycled,share,price,rent,mc_ext,krecy,inv_recy,scrap_total,cum_depl' /;
loop(t$tm(t),
    put (1974 + ord(t)):0:0, ','
        rpt_primary(t):12:6, ','
        rpt_recycled(t):12:6, ','
        rpt_recycle_share(t):12:6, ','
        rpt_price(t):12:6, ','
        rpt_rent(t):12:6, ','
        rpt_mc_ext(t):12:6, ','
        rpt_krecy(t):12:6, ','
        rpt_inv_recy(t):12:6, ','
        rpt_scrap_total(t):12:6, ','
        rpt_cum_depl(t):12:6 /;
);
putclose csv;