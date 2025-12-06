import numpy as np
import logging
import copy
import help_tools

import design_vessel
import plot

logger = logging.getLogger('design')
logger_ref = logging.getLogger('ref')

class Design:
    def __init__(self):
        self.name = "Design"
        self.config = None # Store the configuration dictionary

    def define(self, config):
        """Define the design using a configuration dictionary"""
        self.config = config

    def extract_for_partial_object(self, partial_hash, partial_deps):

        z_analysis = partial_deps[0]['z_analysis']

        self.partial_hash = partial_hash

        logger.debug(f"Extracting analysis layups forces for z_analysis: {z_analysis}")
        self.vessel.extract_for_partial_object(z_analysis)
    
    def run(self, variation_name, full_hash, folder_paths, parallel, material):

        logger.info(f"Calculating design of variation '{variation_name}'")
        
        # Get the nested vessel configuration components directly
        config_dimensioning_parameter = self.config['dimensioning_parameter']
        config_vessel_geometry = self.config['vessel_geometry']
        config_calculation_parameter = self.config['calculation_parameter']
        
        vessel_mode = config_vessel_geometry['mode']

        self.composite_virgin = copy.copy(material.composite_virgin)

        self.full_hash = full_hash
        self.variation_name = variation_name

        self.vessel = design_vessel.Vessel()
                
        if vessel_mode == 'entire_vessel':

            config_sub_components = self.config['sub_components']

            if 'layup_type' in config_vessel_geometry and config_vessel_geometry['layup_type'] == 'import':
                # For imported layup, manufacturing and optimisation are not needed
                self.manufacturing = None
                self.optimisation = None
            else:
                # For calculated layup create optimisation from config
                config_optimisation = self.config['optimisation']
                self.optimisation = OptimisationProperties()
                self.optimisation.define(**config_optimisation)

            # For pre-defined layups this only contains T_cure
            config_manufacturing = self.config['manufacturing']
            self.manufacturing = ManufacturingTechnology()
            self.manufacturing.define(**config_manufacturing)

            # Create liner from config
            self.liner = Liner()
            self.liner.define(**config_sub_components)
            
            # Define material, liner, manufacturing and optimisation for the vessel
            # Calculation of the geometry vessel.get_z_r() is done in the define function
            self.vessel.define(
                config_dimensioning_parameter,
                config_vessel_geometry,
                config_calculation_parameter,
                config_sub_components,
                self.liner,
                self.manufacturing,
                self.optimisation,
                self.variation_name,
                folder_paths['database_design_vessel_geometry']
            )

            self.vessel.calculate(self.composite_virgin)

            self.vesselproperties = design_vessel.VesselProperties()

            self.vesselproperties.evaluate(self.vessel, self.liner.rho_liner, self.composite_virgin.rho_cfrp)

            # ---- Summary erzeugen und im Objekt bereitstellen
            self.summary = self.vesselproperties.summary()

            # ---- Kurzes Log (immer sichtbar)
            logger.info(
                f"[{self.summary['name']}] V_H2={self.summary['V_hydrogen_L']:.2f} L | "
                f"m_H2={self.summary['m_hydrogen_kg']:.3f} kg | "
                f"m_vessel={self.summary['m_vessel_kg']:.3f} kg | "
                f"GD={self.summary['gravim_density_pct']:.2f} %"
            )

            self.vessel.V_cfrp = self.vesselproperties.V_cfrp

        elif vessel_mode == 'single_layup':

            self.vessel.define(config_dimensioning_parameter, config_vessel_geometry, config_calculation_parameter)
            self.vessel.single_layup(self.composite_virgin)

            config_manufacturing = self.config['manufacturing']
            self.manufacturing = ManufacturingTechnology()
            self.manufacturing.define(**config_manufacturing)

        # logger.debug(f'vessel.analysis_layups = {self.vessel.analysis_layups}')

        logger.debug(f"Composite virgin material properties: {self.composite_virgin.__dict__}")

        logger.info(f"Finalized design of variation '{variation_name}'")


    def export(self, folder_paths, config_hash, config_export, variation_name):

        # logger.debug(f'a/b = {self.vessel.a/self.vessel.b}; t_iso = {self.vessel.t_iso[200:250]}; phi_iso = {self.vessel.phi_iso[200:250]}; self.p_nwp = {self.vessel.p_nwp}; self.S = {self.vessel.S};self.composite = {self.vessel.composite.__dict__};self.vessel.r_i_liner = {self.vessel.r_i_liner}; m_cfrp_iso = {self.vesselproperties.m_cfrp_iso}; m_liner = {self.vesselproperties.m_liner}; m_cfrp = {self.vesselproperties.m_cfrp}')

        logger.debug(f"Export called for variation {variation_name} with hash {config_hash}, config_export type: {type(config_export)}, value: {config_export}")

        if self.vessel.mode == 'entire_vessel':
            if config_export['design']['layup']['interp']:
                self.vessel.export_xlsx(folder_paths['result_export_design_layup_interp'] / f'{variation_name}_{config_hash}_layup_interp.xlsx')
            if config_export['design']['layup']['raw']:
                self.vessel.export_xlsx_raw(folder_paths['result_export_design_layup_raw'] / f'{variation_name}_{config_hash}_layup_raw.xlsx')
            if config_export['design']['properties']:
                self.vesselproperties.export_xlsx(folder_paths['result_export_design_vessel_properties'] / f'{variation_name}_{config_hash}_vessel_properties.xlsx', self.vessel.wound_layup)
            if config_export['design']['analysis_details']:
                self.vessel.export_analysis_summary(folder_paths['result_export_design_analysis_details'] / f'{variation_name}_{config_hash}_analysis_details.xlsx')


    def plot(self, folder_paths, plot_content, plot_content_generic, plot_style, config_hash, variation_name):
        logger.debug('Entering design.plot()')
        
        plot.plot_vessel_layup(self, folder_paths, plot_content, plot_content_generic, plot_style, config_hash, variation_name)


#************************************************************************
# Define an Optimisation Properties Class
#************************************************************************
class OptimisationProperties:
    def __init__(self):
        # Maximum allowable angle deviation for new layer beginnings
        self.epsilon_phi_helical = 100.0
        self.epsilon_phi_hoop = 100.0
        self.n_idx = 0
        self.n_idx_first_section = None
        self.n_idx_layer_overlap = 0
        self.delta_lamb = 0.0
        self.epsilon_MSD = 0.0
        self.delta_h = 0.0
        self.m_R_optimisation = True
    
    def define(self, n_idx, n_idx_first_section, n_idx_layer_overlap, delta_lamb, epsilon_MSD,**params):
        global errorString
        try:
            self.n_idx = int(n_idx)

            if n_idx_first_section:
                self.n_idx_first_section = int(n_idx_first_section)
            else:
                self.n_idx_first_section = None
            self.n_idx_layer_overlap = int(n_idx_layer_overlap)
            self.delta_lamb = float(delta_lamb)
            self.epsilon_MSD = float(epsilon_MSD)
        except:
            exit(errorString[9])
        if 'epsilon_phi_helical' in params:
            self.epsilon_phi_helical = float(params['epsilon_phi_helical'])
        if 'epsilon_phi_hoop' in params:
            self.epsilon_phi_hoop = float(params['epsilon_phi_hoop'])
        if 'delta_h' in params:
            self.delta_h = float(params['delta_h'])
        if 'm_R_optimisation' in params:
            self.m_R_optimisation = params['m_R_optimisation']
        if 'n_sec' in params:
            self.n_sec = int(params['n_sec'])
        else:
            self.dsec = float(params['dsec'])

#************************************************************************
#	**Define a Manufacturing Technology Class
#************************************************************************
class ManufacturingTechnology:
    def __init__(self):
        self.b_T = 0.0
        self.t_T = 0.0
        self.mu = 0.0
        self.T_cure = 0.0
    def define(self, b_T=None, t_T=None, mu=None, T_cure=None, **params):
        global errorString
        try:
            if 'tex' in params:
                tex = float(params['tex'])
                self.tex = tex
                self.b_T = tex * 5E-3
                self.t_T = tex * 2.5625E-4
            else:
                if b_T is not None:
                    self.b_T = float(b_T)
                if t_T is not None:
                    self.t_T = float(t_T)
            if mu is not None:
                self.mu = float(mu) + 1e-8
            if T_cure is not None:
                self.T_cure = float(T_cure)
        except:
            exit(errorString[0])

#************************************************************************
#	**Define a Liner Material Class
#************************************************************************
class Liner:
    def __init__(self):
        self.rho_liner = 0.0
        self.perm_liner = None
        self.t_liner = None

    def define(self, rho_liner, **params):
        global errorString

        try:
            self.rho_liner = float(rho_liner)
        except:
            exit(errorString[0])
        if 't_liner' in params:
            self.t_liner = float(params['t_liner'])
        else:
            try:
                self.perm_liner = float(params['perm_liner'])
                self.Q_V_max = float(params['Q_V_max'])
            except:
                exit(errorString[13])

    def liner_thickness(self,z_i_cfrp, r_i_cfrp, p_nwp):
        
        # if t_liner is set, no liner thickness is calculated
        if self.t_liner == None:
            A_i = 0
            V_i = 0
            
            for i in range(len(z_i_cfrp)-1):
                
                # A_i_segment = pi * (r_i[i] + r_i[i+1]) * np.sqrt((z_i[i+1] - z_i[i])**2 + (r_i[i+1] - r_i[i])**2 )
                
                A_i_segment = help_tools.truncated_cone_area(z_i_cfrp[i],z_i_cfrp[i+1],r_i_cfrp[i],r_i_cfrp[i+1])
                
                A_i += A_i_segment
                
                # V_i_segment = (1/3) * np.pi * (r_i[i]**2 + r_i[i]*r_i[i+1] + r_i[i+1]**2) * (z_i[i+1] - z_i[i])
                
                V_i_segment = help_tools.truncated_cone_volume(z_i_cfrp[i],z_i_cfrp[i+1],r_i_cfrp[i],r_i_cfrp[i+1])
                
                V_i += V_i_segment
            
            ## Maximum allowable flow rate per volume water capacity Q/V in ml/hr/l
            ## Conversion of ml/hr/l in 1/s
            Q_V_max = self.Q_V_max / (1000 * 3600)
            
            ## P_mat is conversed from m^2/s to mm^2/s
            self.t_liner = self.perm_liner * 1E6 * p_nwp * A_i / V_i / Q_V_max

