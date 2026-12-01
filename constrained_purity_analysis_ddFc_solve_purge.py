from helper_functions import *
import os
plt.switch_backend('Agg') # save images without opening windows

# Purge fraction is an UNKNOWN here. Release efficiency is fixed (it cannot practically be changed).
# The purity spec alone gives one equation for two unknowns (Q_org and purge fraction), so a Rh recovery target
# is also specified. Unknowns solved together: stage concentrations, recycled q_in, Q_org, purge fraction.
# Note: in this model release and purge only enter through f=(1-purge)*(1-release) (q_in=f*q_out),
# so the solution is really for f, and purge=1-f/(1-release).

ligand='ddFc'
PGM_labels=['Pt','Pd','Rh']
q_max_arr = np.array([0.283184293825222,0.56945642916197,0.00376986289722275]) #mol PGM/mol ddFc
K_Eq_arr = np.array([1822.21079088769,2662.60590731049, 2401.50309384427]) #ddFc

total_conc_ppm_mass=500 # mg/L
rel_mol_frac_arr=np.array([.45, .45, .1]) #Pt, Pd, Rh
MW_arr=np.array([195.084,106.42,102.91])
C_in=ppm_mass_tot_to_M_concs(total_conc_ppm_mass ,rel_mol_frac_arr,MW_arr)

C_lig=0.1 #mols of ligand/L solution
Q_aq=1 # L/time

starting_stage=3
highest_stage=12
n_stages_arr=np.arange(starting_stage,highest_stage+1)

desired_purity_Rh=95 # % Rh purity in aqueous exit
desired_recovery_Rh=90 # % Rh recovery in aqueous exit (second spec that closes the system)
release_efficiency=0.4 # fixed

price_arr=np.array([33730.32258,32929.67742, 164946.129])/1000*MW_arr # $/kg PGM --> $/mol PGM, Source, Johnson Matthey

out_dir='solve_purge_results'
os.makedirs(out_dir,exist_ok=True)

# 1) required purge fraction, Q_org and q_in for each number of stages at the specified purity and recovery
rows=[]
for n_stages in n_stages_arr:
    sol=solve_purge_and_Qorg_for_Rh_spec(C_in,C_lig,Q_aq,n_stages,q_max_arr,K_Eq_arr,release_efficiency,desired_purity_Rh,desired_recovery_Rh)
    if not sol['converged']:
        print(f'n_stages={n_stages}: no purge fraction in [0,1] gives {desired_purity_Rh}% purity with {desired_recovery_Rh}% recovery (residual {sol["residual_norm"]:.1e})')
    else:
        print(f'n_stages={n_stages}: purge={sol["purge_fraction"]:.4f}, Q_org={sol["Q_org"]:.4f} L/time, q_in={sol["q_in"]}, '
              f'purity={sol["purity"]:.3f}%, recovery={sol["recovery"]:.3f}%', flush=True)
        title=(f'{ligand}, {n_stages} stages, release={release_efficiency} (fixed), solved purge={sol["purge_fraction"]:.4f}, '
               f'Q_org={sol["Q_org"]:.4g} L/time, Rh purity={sol["purity"]:.2f}%, Rh recovery={sol["recovery"]:.2f}%')
        plot_stage_profiles_recycle(sol['C_stages'],sol['q_in'],C_in,q_max_arr,K_Eq_arr,PGM_labels,ligand,title,
                                    os.path.join(out_dir,f'stage_profiles_{ligand}_{n_stages}stages_release{release_efficiency}_purity{desired_purity_Rh}_recov{desired_recovery_Rh}.png'))
    row={'Stages':n_stages,'Release Efficiency':release_efficiency,'Converged':sol['converged'],
         'Purge Fraction (solved)':sol['purge_fraction'],'Q_org [L/time] (solved)':sol['Q_org'],
         'Recycle factor (1-purge)(1-release)':sol['recycle_factor'],'Rh Purity [%]':sol['purity'],'Rh Recovery [%]':sol['recovery'],
         'Max Sales Rh [$Rh/L feed basis]':price_arr[-1]*sol['C_out'][-1],'Residual norm':sol['residual_norm']}
    for j,lab in enumerate(PGM_labels):
        row['q_'+lab+'_in (solved) [mol PGM/mol '+ligand+']']=sol['q_in'][j]
        row['q_'+lab+'_out [mol PGM/mol '+ligand+']']=sol['q_out'][j]
        row['C_'+lab+'_out [M]']=sol['C_out'][j]
        row['Overall Mat Bal '+lab+' [mol/time]']=sol['overall_mat_bal'][j]
    rows.append(row)
pd.DataFrame(rows).to_csv(os.path.join(out_dir,f'solve_purge_results_{ligand}_release{release_efficiency}_purity{desired_purity_Rh}_recov{desired_recovery_Rh}.csv'),index=False)

# 2) trade-off: required purge and Q_org vs the Rh recovery target (at the fixed purity), for a few stage counts
recov_targets=np.linspace(50,98,49)
fig,axs=plt.subplots(1,2,figsize=(12,4.8))
trade_rows=[]
for n_stages in [3,6,12]:
    x_prev=None
    R_ok,p_ok,Q_ok=[],[],[]
    for R in recov_targets:
        sol=solve_purge_and_Qorg_for_Rh_spec(C_in,C_lig,Q_aq,n_stages,q_max_arr,K_Eq_arr,release_efficiency,desired_purity_Rh,R,x_guess=x_prev)
        if sol['converged']:
            x_prev=sol['x']
            R_ok.append(R); p_ok.append(sol['purge_fraction']); Q_ok.append(sol['Q_org'])
            trade_rows.append({'Stages':n_stages,'Rh Recovery target [%]':R,'Purge Fraction':sol['purge_fraction'],'Q_org [L/time]':sol['Q_org']})
        elif len(R_ok)>0:
            # recovery above this is unreachable even with purge=1 (no recycle), so stop the sweep for this stage count
            print(f'{n_stages} stages: max Rh recovery at {desired_purity_Rh}% purity is between {R_ok[-1]:.0f}% and {R:.0f}%')
            break
    axs[0].plot(R_ok,p_ok,'-o',ms=3,label=f'{n_stages} stages')
    axs[1].plot(R_ok,Q_ok,'-o',ms=3,label=f'{n_stages} stages')
axs[0].set_ylabel('Required purge fraction'); axs[1].set_ylabel('Required Q_org [L/time]')
for ax in axs:
    ax.set_xlabel('Rh recovery target [%]'); ax.grid(alpha=0.3); ax.legend()
fig.suptitle(f'{ligand}: purge fraction and Q_org needed for {desired_purity_Rh}% Rh purity, release={release_efficiency} (fixed)')
fig.tight_layout(); fig.savefig(os.path.join(out_dir,f'purge_and_Qorg_vs_recovery_target_release{release_efficiency}_purity{desired_purity_Rh}.png'),dpi=150); plt.close(fig)
pd.DataFrame(trade_rows).to_csv(os.path.join(out_dir,f'purge_tradeoff_{ligand}_release{release_efficiency}_purity{desired_purity_Rh}.csv'),index=False)
print('Done.')
