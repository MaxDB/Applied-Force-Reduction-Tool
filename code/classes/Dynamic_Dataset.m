classdef Dynamic_Dataset
        %Creates and stores dynamic results: periodic orbits, backbone curves, FRFs ect... 
    properties
        num_solutions
        solution_types
        
        Dynamic_Model
        Additional_Output
    end
    
    methods
        function obj = Dynamic_Dataset(Model,varargin)
            num_args = length(varargin);
            if mod(num_args,2) == 1
                error("Invalid keyword/argument pairs")
            end
            keyword_args = varargin(1:2:num_args);
            keyword_values = varargin(2:2:num_args);

            
            Model_Nc = [];

            for arg_counter = 1:num_args/2
                switch keyword_args{arg_counter}
                    case "Nonconservative_Model"
                        Model_Nc = keyword_values{arg_counter};
                    otherwise
                        error("Invalid keyword: " + keyword_args{arg_counter})
                end
            end
            %-------------------------------------------------------------%


            obj.Dynamic_Model = Model;

            obj.Additional_Output.output = "none";
            obj.num_solutions = 0;
            obj.solution_types = {};
        end
        %-----------------------------------------------------------------%
        function obj = add_additional_output(obj,Additional_Output)
            if ~isfield(Additional_Output,"special_points")
                Additional_Output.special_points = [];
            end
            
            Rom = obj.Dynamic_Model;
            switch Additional_Output.output
                case "physical displacement"
                    dof_bcs = Rom.Model.dof_boundary_conditions;
                    num_dof = Rom.Model.num_dof;
                    Disp_Poly = Rom.Physical_Displacement_Polynomial;
                   
                    
                    if isstruct(Additional_Output.dof)
                        dof_coords = Additional_Output.dof.position;
                        dof_direction = Additional_Output.dof.direction;

                        geometry = load_geometry(obj.Dynamic_Model.Model);
                        node_position = read_abaqus_node_position(geometry);


                        node_displacement = node_position - dof_coords;
                        node_distance = sqrt(sum(node_displacement.^2,2));
                        [min_distance,closest_node] = min(node_distance); %#ok<ASGLU>

                        num_dimensions = get_num_node_dimensions(obj.Dynamic_Model.Model);
                        Additional_Output.dof = (closest_node-1)*num_dimensions + dof_direction;
                    end

                    if isnumeric(Additional_Output.dof)

                        node_map = 1:(Rom.Model.num_dof + numel(dof_bcs));
                        node_map(dof_bcs) = [];
                        control_dof = find(node_map == Additional_Output.dof);
                        Additional_Output.control_dof = control_dof;
                    end


                    disp_func = @(input_disp) additional_physical_displacement(input_disp,Disp_Poly,Additional_Output,num_dof,dof_bcs);
                    Additional_Output.output_func = disp_func;
                    
                    Model = Rom.Model;
                    if Model.system_type == "direct"
                        [full_evecs,~] = eig(Model.stiffness,Model.mass);
                        disp_func = @(input_disp) full_evecs(Additional_Output.dof,:)*input_disp;
                        switch Additional_Output.type
                            case "max"
                                Additional_Output.fom_output_func = @(input_disp)max(abs(disp_func(input_disp)));
                        end
                    end

            end
            obj.Additional_Output = Additional_Output;
        end
        %-----------------------------------------------------------------%

        %-----------------------------------------------------------------%
        % Creation
        %-----------------------------------------------------------------%
        function obj = add_backbone(obj,mode_num,varargin)
            backbone_time_start = tic;

            num_args = length(varargin);
            if mod(num_args,2) == 1
                error("Invalid keyword/argument pairs")
            end
            keyword_args = varargin(1:2:num_args);
            keyword_values = varargin(2:2:num_args);

            Continuation_Opts = struct([]);
            type = "rom";
            if isequal(obj.Dynamic_Model.Model.reduced_modes,0)
                type = "fom";
            end
            initial_condition = [];
            Restart_Data.initial_solution_type = "initial_solution";

            for arg_counter = 1:num_args/2
                switch keyword_args{arg_counter}
                    case "type"
                        type = keyword_values{arg_counter};
                    case "opts"
                        Continuation_Opts = keyword_values{arg_counter};
                    case "ic"
                        initial_condition = keyword_values{arg_counter};
                    case "restart"
                        Restart_Data = keyword_values{arg_counter};
                    otherwise
                        error("Invalid keyword: " + keyword_args{arg_counter})
                end
            end
            %-------------------------------------------------------------%
            BB_Settings.mode_num = mode_num;
            BB_Settings.type = type;
            BB_Settings.solution_num = obj.num_solutions + 1;
            BB_Settings.Continuation_Opts = Continuation_Opts;
            BB_Settings.Additional_Output = obj.Additional_Output;
            BB_Settings.initial_condition = initial_condition;
            BB_Settings.Restart_Data = Restart_Data;

            Rom = obj.Dynamic_Model;
            BB_Sol = Backbone_Solution(Rom,BB_Settings);

            obj.num_solutions = obj.num_solutions + 1;
            obj.solution_types{obj.num_solutions} = BB_Sol.Solution_Type;
            obj.solution_types{obj.num_solutions}.validated = false;
            obj.save_solution(BB_Sol,obj.num_solutions)

            backbone_time = toc(backbone_time_start);
            log_message = sprintf("Backbone: %u orbits in %.1f seconds" ,BB_Sol.num_orbits,backbone_time);
            logger(log_message,1)
        end
        %-----------------------------------------------------------------%        
        function obj = restart_point(obj,solution_num,orbit_num,type,varargin)
            restart_time_start = tic;
            num_args = length(varargin);
            if mod(num_args,2) == 1
                error("Invalid keyword/argument pairs")
            end
            keyword_args = varargin(1:2:num_args);
            keyword_values = varargin(2:2:num_args);

            Continuation_Opts = struct([]);
            Force_Data = struct([]);
            Damping_Data = struct([]);

            for arg_counter = 1:num_args/2
                switch keyword_args{arg_counter}
                    case "opts"
                        Continuation_Opts = keyword_values{arg_counter};
                    case "forcing"
                        Force_Data = keyword_values{arg_counter};
                    case "damping"
                        Damping_Data = keyword_values{arg_counter};
                    otherwise
                        error("Invalid keyword: " + keyword_args{arg_counter})
                end
            end
            %-------------------------------------------------------------%
            % Rom = obj.Dynamic_Model;
            switch type
                case "IC"
                    point_index = obj.get_special_point(solution_num,type);
            end

            if isstring(orbit_num)
                if orbit_num == "all"
                    orbit_num = 1:size(point_index,1);
                end
            end
            num_orbits = length(orbit_num);
            for iOrbit = 1:num_orbits
                % next_solution_num = obj.num_solutions + 1;

                Solution_Type = obj.solution_types{1,solution_num};
                % model_type = Solution_Type.model_type;

                switch type
                    case "po"
                        orbit = obj.get_orbit(solution_num,orbit_num(iOrbit));
                        t0 = orbit.tbp';
                        z0 = orbit.xbp';

                        switch Solution_Type.orbit_type
                            case "free"
                                obj = obj.add_backbone(0,"opts",Continuation_Opts,"ic",{t0,z0},"type",Solution_Type.model_type);
                            case "forced"
                                p0 = 2*pi/orbit.T;
                                obj = obj.add_forced_response(Force_Data,Damping_Data,"opts",Continuation_Opts,"ic",{t0,z0,p0},"type",Solution_Type.model_type);
                        end
                    case "BP"
                        bp_index = obj.get_special_point(solution_num,"BP");
                        orbit_id = bp_index(orbit_num(iOrbit));
                        Restart_Data.orbit_id = orbit_id;
                        Restart_Data.sol_num = solution_num;
                        Restart_Data.initial_solution_type = "branch_point";


                        obj = obj.add_backbone(0,"opts",Continuation_Opts,"type",Solution_Type.model_type,"restart",Restart_Data);
                    case "PD"
                        pd_index = obj.get_special_point(solution_num,"PD");
                        orbit_id = pd_index(orbit_num(iOrbit));
                        Restart_Data.orbit_id = orbit_id;
                        Restart_Data.sol_num = solution_num;
                        Restart_Data.initial_solution_type = "period_doubling";
           

                        % obj = obj.add_backbone(0,"opts",Continuation_Opts,"type",Solution_Type.model_type,"restart",Restart_Data);

                        orbit = obj.get_orbit(solution_num,orbit_id);
                        t_base = orbit.tbp';
                        z_base = orbit.xbp';

                        z0 = [z_base,z_base(:,2:end)];

                        t_shift = t_base + t_base(end);
                        t0 = [t_base, t_shift(2:end)];

                        obj = obj.add_backbone(0,"opts",Continuation_Opts,"ic",{t0,z0},"type",Solution_Type.model_type);

                    case "IC"
                        orbit = obj.get_orbit(solution_num,point_index(orbit_num(iOrbit)));

                        t0 = orbit.tbp';
                        z0 = orbit.xbp';
                        p0 = Solution_Type.frequency;

                        Sol = obj.load_solution(solution_num);
                        Force_Data = Sol.Force_Data;
                        Damping_Data = Sol.Damping_Data;

                        Force_Data.continuation_variable = "frequency";
                        Force_Data = rmfield(Force_Data,"frequency");
                        Force_Data.amplitude = orbit.p;

                        obj = obj.add_forced_response(Force_Data,Damping_Data,"opts",Continuation_Opts,"ic",{t0,z0,p0});
                        % coco_forced_response(t0,z0,p0,Rom,model_type,obj.Continuation_Options,next_solution_num,obj.Additional_Output,Nonconservative_Inputs);
                        % 
                        % obj = obj.analyse_solution(next_solution_num);
                        % 
                        % Solution_Type = rmfield(Solution_Type,"frequency");
                        % Solution_Type.amplitude = orbit.p;
                        % obj.solution_types{1,next_solution_num} = Solution_Type;
                        % obj.num_solutions = next_solution_num;
                        % 
                        % obj.save_solution("coco_frf",next_solution_num,Nonconservative_Inputs)
                    case "amplitude"
                        
                    case "force"
                        % orbit = obj.get_orbit(solution_num,orbit_num(iOrbit));
                        % 
                        % t0 = orbit.tbp';
                        % z0 = orbit.xbp';
                        % p0 = Solution_Type.amplitude;
                        % 
                        % 
                        % 
                        % data_path = obj.Dynamic_Model.data_path;
                        % solution_name = data_path + "dynamic_sol_" + solution_num;
                        % load(solution_name + "\Nonconservative_Inputs.mat","Nonconservative_Inputs")
                        % 
                        % Nonconservative_Inputs.continuation_variable = "amplitude";
                        % Nonconservative_Inputs.frequency = obj.frequency{1,solution_num}(orbit_num(iOrbit));
                        % 
                        % Nonconservative_Inputs = rmfield(Nonconservative_Inputs,"amplitude");
                        % 
                        % coco_forced_response(t0,z0,p0,Rom,model_type,obj.Continuation_Options,next_solution_num,obj.Additional_Output,Nonconservative_Inputs);
                        % obj = obj.analyse_solution(next_solution_num);
                        % 
                        % Solution_Type = rmfield(Solution_Type,"amplitude");
                        % Solution_Type.frequency = obj.frequency{1,solution_num}(orbit_num(iOrbit));
                        % obj.solution_types{1,next_solution_num} = Solution_Type;
                        % obj.num_solutions = next_solution_num;
                        % 
                        % obj.save_solution("coco_frf",next_solution_num,Nonconservative_Inputs)
                    case "frf_to_bb"
                        orbit = obj.get_orbit(solution_num,orbit_num(iOrbit));

                        t0 = orbit.tbp';
                        z0 = orbit.xbp';

                        Sol = obj.load_solution(solution_num);
                        switch class(Sol)
                            case "Forced_Solution"
                                Force_Data = Sol.Force_Data;
                                Damping_Data = Sol.Damping_Data;
                                p0 = 1;

                            case "Backbone_Solution"
                                Force_Data.continuation_variable = "epsilon";
                                p0 = 0;
                        end
                        
                        Force_Data.frequency = Sol.frequency(orbit_num(iOrbit));
                        Force_Data.continuation_variable = "epsilon";
                        obj = obj.frf_to_bb(Force_Data,Damping_Data,"opts",Continuation_Opts,"ic",{t0,z0,p0});
                    case "epsilon_to_frf"
                        Sol = obj.load_solution(solution_num);
                        Force_Data = Sol.Solution_Type.Force_Data;
                        Damping_Data = Sol.Solution_Type.Damping_Data;

                        epsilon = Sol.epsilon(orbit_num(iOrbit));
                        frequency = Sol.frequency(orbit_num(iOrbit));

                        Force_Data.amplitude = epsilon*Force_Data.amplitude;
                        Force_Data.frequency = frequency;
                        Damping_Data.mass_factor = epsilon*Damping_Data.mass_factor;
                        Damping_Data.stiffness_factor = epsilon*Damping_Data.stiffness_factor;

                        Orbit = obj.get_orbit(solution_num,orbit_num(iOrbit));
                        initial_orbit = {Orbit.tbp',Orbit.xbp',frequency};
                        
                        obj = obj.add_forced_response(Force_Data,Damping_Data,"ic",initial_orbit,"opts",Continuation_Opts);
                        
                end


            end
            restart_time = toc(restart_time_start);
            log_message = sprintf("Restart: %.1f seconds" ,restart_time);
            logger(log_message,1)
        end
        %-----------------------------------------------------------------%
        function obj = add_orbits(obj,solution_num,orbit_span,varargin)
            num_args = length(varargin);
            if mod(num_args,2) == 1
                error("Invalid keyword/argument pairs")
            end
            keyword_args = varargin(1:2:num_args);
            keyword_values = varargin(2:2:num_args);

            Continuation_Opts = struct([]);

            for arg_counter = 1:num_args/2
                switch keyword_args{arg_counter}
                    case "opts"
                        Continuation_Opts= keyword_values{arg_counter};
                    otherwise
                        error("Invalid keyword: " + keyword_args{arg_counter})
                end
            end


            %-------------------------------
            Sol = obj.load_solution(solution_num);
            freq_range = Sol.frequency(orbit_span);
            freq_diff = 0.01*abs(diff(freq_range));
            freq_range = [min(freq_range)-freq_diff,max(freq_range)+freq_diff];
            Continuation_Opts.frequency_range = freq_range;

            switch Sol.Solution_Type.orbit_type
                case "free"
                    Force_Data = [];
                    Damping_Data = [];
                case "forced"
                    Force_Data = Sol.Solution_Type.Force_Data;
                    Damping_Data = Sol.Solution_Type.Damping_Data;    
            end
            obj = obj.restart_point(solution_num,orbit_span(1),"po","opts",Continuation_Opts,"forcing",Force_Data,"damping",Damping_Data);
        end
        %-----------------------------------------------------------------%
        function obj = add_forced_response(obj,Force_Data,Damping_Data,varargin)
            num_args = length(varargin);
            if mod(num_args,2) == 1
                error("Invalid keyword/argument pairs")
            end
            keyword_args = varargin(1:2:num_args);
            keyword_values = varargin(2:2:num_args);

            Continuation_Opts = struct([]);
            type = "rom";
            if isequal(obj.Dynamic_Model.Model.reduced_modes,0)
                type = "fom";
            end
            initial_condition = [];
            backbone_orbit = [];

            for arg_counter = 1:num_args/2
                switch keyword_args{arg_counter}
                    case "type"
                        type = keyword_values{arg_counter};
                    case "opts"
                        Continuation_Opts = keyword_values{arg_counter};
                    case "ic"
                        initial_condition = keyword_values{arg_counter};
                    case "backbone orbit"
                        backbone_orbit = keyword_values{arg_counter};
                    case "method"
                        frf_method = keyword_values{arg_counter};
                    otherwise
                        error("Invalid keyword: " + keyword_args{arg_counter})
                end
            end
            %-------------------------------------------------------------%


            % obj.num_solutions = obj.num_solutions + 1;
            % obj.solution_types{obj.num_solutions} = BB_Sol.Solution_Type;
            % obj.solution_types{obj.num_solutions}.validated = false;
            % obj.save_solution(BB_Sol)
            if ~isempty(backbone_orbit)
                Free_Orbit = obj.get_orbit(backbone_orbit(1),backbone_orbit(2));
                frequency = 2*pi/Free_Orbit.T;
                z0 = Free_Orbit.xbp(1,:)';
                Force_Data.frequency = frequency;
                FRF_Settings.z0 = z0;
            end


            FRF_Settings.Force_Data = Force_Data;
            FRF_Settings.Damping_Data = Damping_Data;
            FRF_Settings.Continuation_Opts = Continuation_Opts;
            FRF_Settings.solution_num = obj.num_solutions + 1;
            FRF_Settings.Additional_Output = obj.Additional_Output;
            FRF_Settings.type = type;
            FRF_Settings.initial_condition = initial_condition;
            
            Rom = obj.Dynamic_Model;
            FRF_Sol = Forced_Solution(Rom,FRF_Settings);

           
            obj.num_solutions = obj.num_solutions + 1;
            obj.solution_types{obj.num_solutions} = FRF_Sol.Solution_Type;
            obj.solution_types{obj.num_solutions}.Force_Data = Force_Data;
            obj.solution_types{obj.num_solutions}.Damping_Data = Damping_Data;
            obj.solution_types{obj.num_solutions}.validated = false;
            obj.save_solution(FRF_Sol,obj.num_solutions)
        end
        %-----------------------------------------------------------------%
        function obj = frf_to_bb(obj,varargin)
            num_args = length(varargin);
            if mod(num_args,2) == 1
                error("Invalid keyword/argument pairs")
            end
            keyword_args = varargin(1:2:num_args);
            keyword_values = varargin(2:2:num_args);

            Continuation_Opts = struct([]);
            type = "rom";
            initial_condition = [];
            starting_orbit = [];
            Force_Data = [];
            Damping_Data = [];

            for arg_counter = 1:num_args/2
                switch keyword_args{arg_counter}
                    case "type"
                        type = keyword_values{arg_counter};
                    case "opts"
                        Continuation_Opts = keyword_values{arg_counter};
                    case "ic"
                        initial_condition = keyword_values{arg_counter};
                    case "orbit"
                        starting_orbit = keyword_values{arg_counter};
                    case "forcing"
                        Force_Data = keyword_values{arg_counter};
                    case "damping"
                        Damping_Data = keyword_values{arg_counter};
                    otherwise
                        error("Invalid keyword: " + keyword_args{arg_counter})
                end
            end
            %-------------------------------------------------------------%
            if ~isempty(starting_orbit)
                Sol = obj.load_solution(starting_orbit(1));
                Force_Data = Sol.Solution_Type.Force_Data;
                Damping_Data = Sol.Solution_Type.Damping_Data;
                
                Orbit = obj.get_orbit(starting_orbit(1),starting_orbit(2));
                initial_condition = {Orbit.tbp',Orbit.xbp',1};
            end

            %--
            FRF_Settings.Force_Data = Force_Data;
            FRF_Settings.Damping_Data = Damping_Data;
            FRF_Settings.Continuation_Opts = Continuation_Opts;
            FRF_Settings.solution_num = obj.num_solutions + 1;
            FRF_Settings.Additional_Output = obj.Additional_Output;
            FRF_Settings.type = type;
            FRF_Settings.initial_condition = initial_condition;

            Rom = obj.Dynamic_Model;
            FRF_To_BB_Sol = FRF_To_BB_Solution(Rom,FRF_Settings);

           
            obj.num_solutions = obj.num_solutions + 1;
            obj.solution_types{obj.num_solutions} = FRF_To_BB_Sol.Solution_Type;
            obj.solution_types{obj.num_solutions}.Force_Data = Force_Data;
            obj.solution_types{obj.num_solutions}.Damping_Data = Damping_Data;
            obj.solution_types{obj.num_solutions}.validated = false;
            obj.save_solution(FRF_To_BB_Sol,obj.num_solutions)

        end
        %-----------------------------------------------------------------%
        function obj = add_full_order_forced_response(obj,Force_Data,Damping_Data,varargin)
            num_args = length(varargin);
            if mod(num_args,2) == 1
                error("Invalid keyword/argument pairs")
            end
            keyword_args = varargin(1:2:num_args);
            keyword_values = varargin(2:2:num_args);

            initial_condition = [];
            ref_solution = [];
            num_periods = [];
            min_incs = 100;
            for arg_counter = 1:num_args/2
                switch keyword_args{arg_counter}
                    case "ic"
                        initial_condition = keyword_values{arg_counter};
                    case "solution"
                        ref_solution = keyword_values{arg_counter};
                    case "num_periods"
                        num_periods = keyword_values{arg_counter};
                    case "num_workers"
                        num_parallel_workers = keyword_values{arg_counter};
                    case "min_incs"
                        min_incs = keyword_values{arg_counter};
                    otherwise
                        error("Invalid keyword: " + keyword_args{arg_counter})
                end
            end
            %-------------------------------------------------------------%
            FRF_Settings.Force_Data = Force_Data;
            FRF_Settings.Damping_Data = Damping_Data;
            FRF_Settings.solution_num = obj.num_solutions + 1;
            FRF_Settings.Additional_Output = obj.Additional_Output;
            FRF_Settings.initial_condition = initial_condition;
            FRF_Settings.reference_data = ref_solution;
            FRF_Settings.num_periods = num_periods;
            FRF_Settings.num_parallel_workers = num_parallel_workers;
            FRF_Settings.min_period_incs = min_incs;

            Rom = obj.Dynamic_Model;
            FRF_Sol = Full_Order_Forced_Solution(Rom,FRF_Settings);


            obj.num_solutions = obj.num_solutions + 1;
            obj.solution_types{obj.num_solutions} = FRF_Sol.Solution_Type;
            obj.solution_types{obj.num_solutions}.validated = false;
            obj.save_solution(FRF_Sol,obj.num_solutions)
        end
        %-----------------------------------------------------------------%

        %-----------------------------------------------------------------%
        % Validation
        %-----------------------------------------------------------------%
        function  [obj,Validated_Sol] = validate_solution(obj,solution_num,L_modes,varargin)
            %-------------------------------------------------------------------------%
            num_args = length(varargin);
            if mod(num_args,2) == 1
                error("Invalid keyword/argument pairs")
            end
            keyword_args = varargin(1:2:num_args);
            keyword_values = varargin(2:2:num_args);

            validation_degree = [];
            load_validation_data = 0;
            Validation_Options = struct([]);

            for arg_counter = 1:num_args/2
                switch keyword_args{arg_counter}
                    case "validation_degree"
                        validation_degree = keyword_values{arg_counter};
                    case "load_data"
                        load_validation_data = keyword_values{arg_counter};
                    case "opts"
                        Validation_Options = keyword_values{arg_counter};
                    otherwise
                        error("Invalid keyword: " + keyword_args{arg_counter})
                end
            end
            %-------------------------------------------------------------------------%



            if isstring(solution_num)
                if solution_num == "last"
                    solution_num = obj.num_solutions;
                end
            end

            Rom = obj.Dynamic_Model;



            Sol = obj.load_solution(solution_num);
            
            L_modes = process_validation_modes(L_modes,obj.Dynamic_Model.Model);
           
            Validated_Sol_Settings.solution_num = solution_num;
            Validated_Sol_Settings.L_modes = L_modes;
            Validated_Sol_Settings.Additional_Output = obj.Additional_Output;
            Validated_Sol_Settings.validation_degree = validation_degree;
            Validated_Sol_Settings.load_validation_data = load_validation_data;
            Validated_Sol_Settings.Validation_Options = Validation_Options;

            switch class(Sol)
                case "Backbone_Solution"
                    Validated_Sol = Validated_Backbone_Solution(Rom,Sol,Validated_Sol_Settings);
                case "Forced_Solution"
                    Validated_Sol = Validated_Forced_Solution(Rom,Sol,Validated_Sol_Settings);
                case "FRF_To_BB_Solution"
                    Validated_Sol = Validated_FRF_To_BB_Solution(Rom,Sol,Validated_Sol_Settings);
            end
            obj.solution_types{solution_num}.validated = true;
            obj.save_solution(Validated_Sol,solution_num)
        end
        %-----------------------------------------------------------------%
        function obj = get_fe_output(obj,fe_output_type,solution_num,orbit_ids)
            if isstring(orbit_ids)
                if orbit_ids == "all"
                    orbit_ids = 1:Sol.num_orbits;
                elseif orbit_ids == "X"
                    orbit_ids = obj.get_special_point(solution_num,orbit_ids);
                end
            end

            FE_Output = obj.load_solution(solution_num,fe_output_type);
            if class(FE_Output) ~= "FE_Orbit_Output" 
                FE_Output = FE_Orbit_Output(obj,fe_output_type,solution_num,orbit_ids);
            else
                FE_Output = FE_Output.add_orbits(obj,orbit_ids);
            end

            save_solution(obj,FE_Output,solution_num)
        end
        %-----------------------------------------------------------------%
        function [q_validation,q_vel_validation] = get_modal_validation_orbit(obj,solution_num,orbit_num)
            Sol_v = obj.load_solution(solution_num,"validation");
            [Orbit,Validation_Orbit] = obj.get_orbit(solution_num,orbit_num,1);
            
            Rom = obj.Dynamic_Model;
            Model = Rom.Model;
            
            %-----------------
            known_modes = Model.reduced_modes;
            known_eval = Model.reduced_eigenvalues;
            num_reduced_modes = length(Model.reduced_eigenvalues);

            if isa(Model.reduced_eigenvectors,"Large_Matrix_Pointer")
                known_evec = Model.reduced_eigenvectors.load();
            else
                known_evec = Model.reduced_eigenvectors;
            end

            lf_modes = Model.low_frequency_modes;
            known_modes = [known_modes,lf_modes];

            orbit_lf_modes = Sol_v.validation_modes;
            r_modes = Model.reduced_modes;
            orbit_h_modes = [r_modes,orbit_lf_modes];


            lf_eval = Model.low_frequency_eigenvalues;
            known_eval = [known_eval;lf_eval];

            if class(Model.low_frequency_eigenvectors) == "Large_Matrix_Pointer"

                lf_evec = Model.low_frequency_eigenvectors.load();
            else
                lf_evec = Model.low_frequency_eigenvectors;
            end
            known_evec = [known_evec,lf_evec];

            %-----------
            state = Orbit.xbp';
            disp_index = 1:num_reduced_modes;
            vel_index = disp_index + num_reduced_modes;

            x = Rom.expand(state(disp_index,:));
            x_dot = Rom.expand_velocity(state(disp_index,:),state(vel_index,:));
            
            data_index = [Model.reduced_modes,Sol_v.validation_modes];
            modal_transform = known_evec'*Model.mass;

            mode_map = ismember(known_modes,data_index);
            q_transform = modal_transform(mode_map,:);
            q = q_transform*x;
            q_dot = q_transform*x_dot;

            q_validation = q + Validation_Orbit.h;
            q_vel_validation = q_dot +Validation_Orbit.h_dot;
        end
        %-----------------------------------------------------------------%

        %-----------------------------------------------------------------%
        % Helpers
        %-----------------------------------------------------------------%
        function update_dyn_data(Dyn_Data)
            data_path = Dyn_Data.Dynamic_Model.data_path;
            save(data_path + "Dyn_Data","Dyn_Data")
        end
        %-----------------------------------------------------------------%
        function save_solution(Dyn_Data,Solution,solution_num)
            data_path = Dyn_Data.Dynamic_Model.data_path;

            solution_name = "dynamic_sol_" + solution_num + "\";
            solution_path = data_path + solution_name;

            switch class(Solution)
                case {"Backbone_Solution","Forced_Solution","FRF_To_BB_Solution"}
                    file_name = "Sol_Data";
                    movefile("data\temp\" + solution_name,solution_path);
                case {"Validated_Backbone_Solution","Validated_Forced_Solution","Validated_FRF_To_BB_Solution"}
                    file_name = "Sol_Data_Validated";
                case "FE_Orbit_Output"
                    file_name = "Sol_Data_" + Solution.fe_output_type;
                case "Full_Order_Forced_Solution"
                    file_name = "Sol_Data";
            end 

            save(solution_path + file_name,"Solution")
            Dyn_Data.update_dyn_data;
        end
        %-----------------------------------------------------------------%
        function [Solution,sol_path] = load_solution(obj,solution_num,type)
            if nargin == 2
                type = "Sol_Data";
            end

            switch type
                case "validation"
                    type = "Sol_Data_Validated";
                case {"periodicity","stress","forced_response"}
                    type = "Sol_Data_" + type;
            end
            data_path = obj.Dynamic_Model.data_path;

            solution_name = "dynamic_sol_" + solution_num + "\";
            solution_path = data_path + solution_name;

            if isfile(solution_path + type + ".mat")
                sol_path = solution_path + type;
                load(sol_path ,"Solution")
                % Solution.solution_path = sol_path;
            elseif type == "Sol_Data_periodicity" && isequal(obj.Dynamic_Model.Model.reduced_modes,0)
                Sol = load(solution_path + "Sol_Data.mat","Solution");
                Sol = Sol.Solution;
                if Sol.Solution_Type.model_type == "fom" && isprop(Sol,"periodicity")
                    Solution = FE_Orbit_Output([]);
                    Solution.fe_output_type = "periodicity";
                    Solution.fe_output = Sol.periodicity;
                    Solution.orbit_labels = 1:Sol.num_orbits;
                    Solution.num_orbits = Sol.num_orbits;
                else
                    Solution = -1;
                    return
                end

            else
                Solution = -1;
                return
            end
            
            switch type
                case "Sol_Data"
                     Solution.Solution_Type = obj.solution_types{solution_num};
                case "Sol_Data_Validated"
           
            end
            
        end
        %-----------------------------------------------------------------%
        function obj = remove_solution(obj,solution_num)
            if isstring(solution_num)
                if solution_num == "all"
                    for iSol = 1:obj.num_solutions
                        obj = obj.remove_solution(1);
                    end
                    return
                end
            end
            %------
            solution_num = sort(solution_num,"descend");
            num_removed_solutions = length(solution_num);

            for iSol = 1:num_removed_solutions

                data_path = obj.Dynamic_Model.data_path;
                sol_path = data_path + "dynamic_sol_" + solution_num(iSol);
                if ~isfolder(sol_path)
                    warning("Solution cannot be removed as it does not exist")
                else
                    rmdir(sol_path,'s')
                end
                
                %------
                num_sols = obj.num_solutions;
                old_sol_names = (solution_num(iSol)+1) : num_sols;
                num_old_sols = length(old_sol_names);
                if ~isempty(old_sol_names)
                    new_sol_names = old_sol_names - 1;
                    for jSol = 1:num_old_sols
                        old_sol_path = data_path + "dynamic_sol_" + old_sol_names(jSol);
                        new_sol_path = data_path + "dynamic_sol_" + new_sol_names(jSol);
                        movefile(old_sol_path,new_sol_path)
                    end
                end

                %------
                obj.num_solutions = num_sols - 1;
                obj.solution_types(:,solution_num(iSol)) = [];
            end
            obj.update_dyn_data;
        end
        %-----------------------------------------------------------------%
        function obj = remove_orbits(obj,solution_num,orbit_num)

        end
        %-----------------------------------------------------------------%
        function [Orbit,Validation_Orbit,solution_name] = get_orbit(obj,solution_num,orbit_num,validated)
            if nargin == 3
                validated = 0;
            end
            Solution = obj.load_solution(solution_num);
            
            data_path = obj.Dynamic_Model.data_path;
            if isprop(Solution,"orbit_labels")
                orbit_labels = Solution.orbit_labels;
            else
                orbit_labels(orbit_num) = orbit_num;
            end

            solution_name = data_path + "dynamic_sol_" + solution_num;

            if isstring(orbit_num) && orbit_num == "last"
                Sol = obj.load_solution(solution_num);
                orbit_num = Sol.num_orbits;
            end
            
            if obj.solution_types{solution_num}.model_type == "fom"
                orbit_path = solution_name+"\sol"+orbit_num + ".mat";
                if isfile(orbit_path)
                    load(orbit_path,"Orbit_Data");
                    Orbit = Orbit_Data;
                else
                    Orbit = [];
                end
                return
            end
            
            if isscalar(orbit_num)
                Orbit = po_read_solution('',convertStringsToChars(solution_name),orbit_labels(orbit_num));
            else
                num_orbits = length(orbit_num);
                Orbit = cell(num_orbits,1);
                for iOrbit = 1:num_orbits
                    Orbit{iOrbit,1} = po_read_solution('',convertStringsToChars(solution_name),orbit_labels(orbit_num(iOrbit)));
                end
            end


            Validation_Orbit = [];
            if isscalar(orbit_num)
                orbit_name = solution_name + "\sol" + orbit_num + "_v.mat";
                if validated && isfile(orbit_name)
                    Validation_Orbit = load(solution_name + "\sol" + orbit_num + "_v.mat");
                end
            else
                Validation_Orbits = cell(num_orbits,1);
                for iOrbit = 1:num_orbits
                    orbit_name = solution_name + "\sol" + orbit_num(iOrbit) + "_v.mat";
                    if validated && isfile(orbit_name)
                        Validation_Orbit = load(solution_name + "\sol" + orbit_num(iOrbit) + "_v.mat");
                    end
                    Validation_Orbits{iOrbit} = Validation_Orbit;
                end
                Validation_Orbit = Validation_Orbits;
            end
            
        end
        %-----------------------------------------------------------------%
        function point_index = get_special_point(obj,solution_num,point_type)
            data_path = obj.Dynamic_Model.data_path;
            solution_name = data_path + "dynamic_sol_" + solution_num;
            bd = coco_bd_read(solution_name);
            orbit_type = coco_bd_col(bd, "TYPE");
            point_index = find(orbit_type == point_type)';
        end
        %-----------------------------------------------------------------%
        function obj = add_nc_validation_shape(obj,Force_Data)
            Model = obj.Dynamic_Model.Model;

            Nc_Data = Nonconservative_Data(Model,Force_Data);
            Static_Data = load_static_data(obj);

            Static_Data = Static_Data.add_perturbation_data(Static_Data.Model.low_frequency_modes,"nc_mode",Nc_Data.orth_force_shape);
            Static_Data.save_data;

            obj.Dynamic_Model.Model = Static_Data.Model;
        end

        %-----------------------------------------------------------------%
        % Overloading 
        %-----------------------------------------------------------------%
        function sz = size(obj,index)
            sz  = [obj.num_solutions,1];
            if nargin == 2
                sz = sz(index);
            end
        end
        %-----------------------------------------------------------------%
        function is_equal = eq(obj_one,obj_two)
            is_equal = false;
            if class(obj_one) ~= class(obj_two)
                return
            end

        end
        %-----------------------------------------------------------------%
        function reduced_dim = get_reduced_dimension(obj)
            reduced_dim = obj.Dynamic_Model.get_reduced_dimension;
        end
    end

end