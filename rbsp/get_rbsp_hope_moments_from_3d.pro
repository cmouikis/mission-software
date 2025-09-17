FUNCTION get_hope_3d_dat,species, energy, probe, filename=filename, path=path, ion = ion

;4/26/2018  Got this version from Chris, modified from Andrew's.  Changed it so it reads the path variables.
; 7/10/2019 Modified so that it includes the counts in the returned structure, so error can be calculated. (LMK)
; 7/12/2019 Found some errors in the density routine, I think.  Need to check further. (LMK)
; 7/17/2019 Erros in the density calculation fixed (CGM)
  hope_fac = 0.9

  get_timespan, time_interval
  
  sat = probe
  probe_str = ['a','b']

  If keyword_set(path) THEN begin 
    path2 = path
  endif else begin

      path2 = GETENV('RBSP_' + STRUPCASE(probe_str(sat-1)) + '_HOPE_PA')

  endelse

  files_found = ''

  date = time_double(STRMID(time_string(time_interval(0)), 0, 4) + $
                     STRMID(time_string(time_interval(0)), 5, 2) + $
                     STRMID(time_string(time_interval(0)), 8, 2)) 
  
  date_str = STRMID(time_string(date), 0, 4) + $
             STRMID(time_string(date), 5, 2) + $
             STRMID(time_string(date), 8, 2)

  IF ~keyword_set(filename) then begin

    get_timespan, time_interval

    t_s=gettime(time_interval(0)) ; start time in tplot-time
    t_e=gettime(time_interval(1)) ; end time in tplot-time  
     
    t_s_str = time_struct(t_s) ; start_time tplot time structure
    t_e_str = time_struct(t_e) ; end_time tplot time structure
     
    mjd_s = JULDAY(t_s_str.month, t_s_str.date, t_s_str.year) ; start julian day
    mjd_e = JULDAY(t_e_str.month, t_e_str.date, t_e_str.year) ; end julian day
     
    ndys = (mjd_e - mjd_s) + 1 ; number of days to be loaded
                                ;Last day is not included if hour=min=sec=0
    IF t_e_str.hour EQ 0 AND t_e_str.min EQ 0 AND t_e_str.sec EQ 0 THEN $
        ndys = ndys - 1
     
      files_found = ''
      files_found2 = ''
      FOR indys = 0, ndys-1 DO BEGIN
        
        date = time_double(STRMID(time_string(time_interval(0)), 0, 4) + $
                           STRMID(time_string(time_interval(0)), 5, 2) + $
                           STRMID(time_string(time_interval(0)), 8, 2)) + $
               indys * 86400.

        date_str = STRMID(time_string(date), 0, 4) + $
                   STRMID(time_string(date), 5, 2) + $
                   STRMID(time_string(date), 8, 2)

        fln2 = 'rbsp' + probe_str(probe-1) + '*ect-hope-*-*3_' + date_str + '*.cdf'
        path_fln = FILE_SEARCH(path2 + '/' + '/' + fln2, count=ifln)

        IF ifln LE 0 THEN BEGIN
          stop
        ENDIF ELSE BEGIN
           files_found = [files_found, path_fln(ifln-1)]
        ENDELSE
        
     ENDFOR
  endif else begin
    fln2 = filename
    path_fln = FILE_SEARCH(path2 + '/' + '/' + fln2, count=ifln)

    IF ifln LE 0 THEN BEGIN
      stop
    ENDIF ELSE BEGIN
      files_found = [files_found, path_fln(ifln-1)]
    ENDELSE

  endelse

  IF N_ELEMENTS(files_found) EQ 1 THEN BEGIN
     MESSAGE, 'No file found', /CONTINUE
  ENDIF ELSE BEGIN
     files_found = files_found(1:N_ELEMENTS(files_found)-1)
  ENDELSE
  
  IF files_found(0) NE '' THEN BEGIN
     
     FOR iday = 0, N_ELEMENTS(files_found)-1 DO BEGIN

        append_flag = 0
        ; Read the contents of the cdf file
        ; and put the cdf structure into
        ; variable kk
        kk = get_cdf_data(file=files_found(iday))

        if species eq 0 then arr_size = kk.fpdu.sizes
        if species eq 1 then arr_size = kk.fedu.sizes
        if species eq 2 then arr_size = kk.fhedu.sizes
        if species eq 3 then arr_size = kk.fodu.sizes

        e_select = dblarr(arr_size[0],arr_size[1],arr_size[2])
        IF SPECIEs NE 1 THEN BEGIN
          for k = 0, arr_size[0] -1 do begin
            for i=0, arr_size[2] - 1 do begin
              if kk.HOPE_ENERGY_ION.data[k,i]  LT energy[1] AND  $
                kk.HOPE_ENERGY_ION.data[k,i] GT energy[0] then $
                e_select[k,*,i] = 1. else  e_select[k,*,i] = 0
            endfor
          endfor
        ENDIF ELSE BEGIN
          for k = 0, arr_size[0] -1 do begin
            for i=0, arr_size[2] - 1 do begin
              if kk.HOPE_ENERGY_ELE.data[k,i]  LT energy[1] AND  $
                kk.HOPE_ENERGY_ELE.data[k,i] GT energy[0] then $
                e_select[k,*,i] = 1. else  e_select[k,*,i] = 0
            endfor
          endfor
        ENDELSE 
           
        alpha = DOUBLE(kk.PITCH_ANGLE.data)
        dalpha = [9.,18.,18.,18.,18.,18.,18.,18.,18.,18.,9.]

        if species EQ 0 then hope_dat = DOUBLE(kk.fpdu.data)* e_select
        if species EQ 1 then hope_dat = DOUBLE(kk.fedu.data)* e_select
        if species EQ 2 then hope_dat = DOUBLE(kk.fhedu.data)* e_select
        if species EQ 3 then hope_dat = DOUBLE(kk.fodu.data)* e_select 

        if species EQ 0 then hope_counts = DOUBLE(kk.counts_p.data)* e_select
        if species EQ 1 then hope_counts = DOUBLE(kk.counts_e.data)* e_select
        if species EQ 2 then hope_counts = DOUBLE(kk.counts_he.data)* e_select
        if species EQ 3 then hope_counts = DOUBLE(kk.counts_o.data)* e_select 

        hope_energy = dblarr(arr_size[0], arr_size[1], arr_size[2])
        hope_dv = hope_energy
        IF species NE 1 THEN BEGIN
          for i = 0, arr_size[1] -1 do begin
            hope_energy[*,i,*] = kk.hope_energy_ion.data[*,*]
            hope_dv[*,i,*] = kk.ENERGY_ION_DELTA.data [*, *]
          endfor
        ENDIF ELSE BEGIN
          for i = 0, arr_size[1] -1 do begin
            hope_energy[*,i,*] = kk.hope_energy_ele.data[*,*]
            hope_dv[*,i,*] = kk.ENERGY_ele_DELTA.data [*, *]
          endfor
        ENDELSE 

        hope_energy = hope_energy * e_select
        hope_dv = hope_dv * e_select
           
        dalpha_new = dblarr(n_elements(hope_dat[0,*,0]),n_elements(hope_dat[0,0,*]))
        alpha_new = dalpha_new

        for i =0, n_elements(hope_dat[0,0,*]) -1 do begin
          alpha_new[*,i] = alpha
          dalpha_new[*,i] = dalpha
        endfor
        if species EQ 0 then fval = kk.fpdu.fillval
        if species EQ 1 then fval = kk.fedu.fillval
        if species EQ 2 then fval = kk.fhedu.fillval
        if species EQ 3 then fval = kk.fodu.fillval

        hope_dat(WHERE(hope_dat EQ fval, /null)) = !values.f_nan

        if species NE 1 then t_ion = DOUBLE(REFORM(kk.epoch_ion.data)) ; Convert from nano seconds to seconds
                                ; Convert the epoch data into "tplot time"
        if species EQ 1 then t_ion = DOUBLE(REFORM(kk.epoch_ele.data)) ; Convert from nano seconds to seconds
                                ; Convert the epoch data into "tplot time"

        time = time_double(time_string(t_ion, /epoch))

        hope_dat = hope_fac * hope_dat * 10. / 1.6e-19 ;convert from 1/cm2-s-ster-keV to 1/m2-s-ster-Joules
                                                       ; eV --> Joules: 1.6e-19
                                                       ; factor of 10: from cm^2 and keV --> m^2 and eV 
        hope_energy = hope_energy * 1.6e-19 ; Convert eV to Joules
        hope_dv = 2. * hope_dv  * 1.6e-19 ; Convert eV to Joules;  LMK Why is there a factor of 2 here? 7/12/2019
                                          ; The factor of 2 is because the dE provided in the cdf file is
                                          ; actually the dE/2.

        data_str = {x: time, y:hope_dat, v:hope_energy, dv: hope_dv, alpha:alpha_new, dalpha:dalpha_new, counts:hope_counts}
        if iday EQ 0 then begin

          t = data_str.x
          dat_y = data_str.y
          dat_v = data_str.v
          dat_dv = data_str.dv
          dat_a =  data_str.alpha
          dat_da = data_str.dalpha
          dat_counts = data_str.counts

        endif else begin
          t = [t,data_str.x]
              
          dat_y = [[[dat_y]], [[data_str.y]]]
          dat_v = [[[dat_v]],[[data_str.v]]]
          dat_dv = [[[dat_dv]], [[data_str.dv]]]
          dat_a =  [[dat_a], [data_str.alpha]]
          dat_da = [[dat_da], [data_str.dalpha]]
          dat_counts = [[[dat_counts]], [[data_str.counts]]]
        endelse

        IF species EQ 1 THEN BEGIN
          good_times = WHERE(dat_v(0,0,*) LT 7.e-17)
          data_x = t[good_times]
          t = data_x 
          dat_y = dat_y[*,*,good_times]
          dat_v = dat_v[*,*,good_times]
          dat_dv= dat_dv[*,*,good_times]
          dat_a = dat_a[*,good_times]
          dat_da =dat_da[*,good_times]
          dat_counts = dat_counts[*,good_times]
        ENDIF 

     endfor 
     data_str = {x: t, y:dat_y, v:dat_v, dv:dat_dv, alpha: dat_a, dalpha:dat_da, counts: dat_counts}

  endif ELSE data_str = {x:'',y:''}
  return, data_str

END

PRO get_rbsp_hope_moments_from_3d, species, probe, energy = energy, filename = filename, mu_spec = mu_spec, path = path, rel04=rel04

  ; Get data
  data_str = get_hope_3d_dat(species, energy, probe, filename=filename, path=path, rel04=rel04)

  ; Set data parameters / labels
  n_time = n_elements(data_str.x)
  n_energy = n_elements(data_str.y(*,0,0))
  n_pa = n_elements(data_str.y(0,*,0))

  probe_str = ['a','b']
  species_str = ['H1','e','He1','O1']
     
  CASE species OF
    0: AMU = 1.0 
    1: AMU=1./1837.
    2: AMU = 4.
    3: AMU = 15.89
  ENDCASE

  sp_tag = 'HOPE_' + STRUPCASE(probe_str(probe-1))

  ; **** Calculate pressure *****
  ; Get pitch angle and delta pitch angles
  alpha = data_str.alpha * !pi / 180. ; in radians
  dalpha = REFORM(data_str.dalpha) * !pi / 180.

  ; Calculate [sines and cosines] * delta(pa) * flux
  spec_perp_weighted = fltarr(n_energy, n_pa, n_time)
  spec_par_weighted  = fltarr(n_energy, n_pa, n_time)
  spec_den_weighted  = fltarr(n_energy, n_pa, n_time) ; (CGM)
  for i = 0, n_energy -1 do begin 
    spec_perp_weighted[i,*,*] =  ((sin(alpha))^3 / 2) * dalpha * REFORM(data_str.y[i,*,*])
    spec_par_weighted[i,*,*] =  (cos(alpha)^2*sin(alpha)) * dalpha * REFORM(data_str.y[i,*,*])
    spec_den_weighted[i,*,*] = sin(alpha) * dalpha * reform(data_str.y[i,*,*]) ; (CGM)
  endfor

  ; Calculate sqrt(2mE)
  ; mp = 1.67e-27 kg
  ; E in Joules
  E_v = sqrt(2. * (1.67e-27 * AMU) * double(data_str.v))

  ; Calculate 2*!pi*sqrt(2mE)*[sine and cosine]*flux*de
  P_par = 2.*!pi * E_v * spec_par_weighted *data_str.dv ;e,pa,time
  P_perp = 2.*!pi * E_v *spec_perp_weighted * data_str.dv ;e,pa,time

  ; Sum over energy and pa to get total pressure    
  press_par = TOTAL(P_par, 1, /nan) ;pa,time
  press_par = TOTAL(press_par, 1, /nan)  ; time

  press_perp = TOTAL(P_perp, 1, /nan)
  press_perp = TOTAL(press_perp, 1, /nan)

  ; Sum over pa to get pressure spectra
  press_spec_perp = TOTAL(P_perp, 2, /nan) ;e,time
  press_spec_par  = TOTAL(P_par, 2, /nan) ;e,time
  
  ; Energy in eV - get average energy over each pa
  e_data =  MEAN(data_str.v,dim = 2)/(1.6e-19) ; Convert Joules to eV
  en_delta_data = MEAN(data_str.dv,dim = 2)/(1.6e-19) ; Convert Joules to eV
     
  press_spec_name_perp = sp_tag + '_perp_p_spec' + '_sp' + STRTRIM(species,2)
  press_spec_name_par  = sp_tag + '_par_p_spec' + '_sp' + STRTRIM(species,2)
  
 ; **** Calculate density *****

  ; Calculate sqrt(2mE)
  E_v = sqrt(2. * 1.67e-27 * AMU * double(data_str.v))

  ; Calculate 2*!pi*sqrt(2mE)*[sine and cosine]*flux*de; LMK there is no weighting here by sine or cosine, despite comment 7/12/2019
  ; And why 4 pi when comment says 2pi? (LMK 7/12/2019)
  n_en_pa1 = 4.*!pi * (1.67e-27 * AMU) * data_str.y * data_str.dv / E_v / 1e6;e,pa,time
  n_en_pa = 2.*!pi * (1.67e-27 * AMU) * spec_den_weighted * data_str.dv / E_v / 1e6 ; (CGM) Use the weight factor instead

  ; Sum over pa and energy to get density spectra and density; 
  dens_spec1 = MEAN(n_en_pa1, DIM=2, /NaN) ; en, time  ; LMK Why is this taking the Mean, instead of sum.  And why no cosine (PA)? 7/12/2019
  dens_spec = total(n_en_pa, 2, /NaN) ; (CGM) Sum instead of average
  dens = TOTAL(dens_spec, 1, /nan)  ; time
  dens1 = TOTAL(dens_spec1, 1, /nan)

  ; Energy in eV - get average energy over each pa
  e_data =  MEAN(data_str.v,dim = 2) / (1.6e-19)
  en_delta_data = MEAN(data_str.dv,dim = 2) / (1.6e-19)
     
  dens_spec_name  = sp_tag + '_dens_spec' + '_sp' + STRTRIM(species,2)
  
  ; Good data test
  ; Energy channel 37 has to have value LT 1e4
  ; !!!! Not sure what the criterion is !!!!!
  good_times = WHERE(e_data(37,*) LT 1e4)
  timex = data_str.x(good_times)
  press_spec_perp = press_spec_perp(*,good_times)
  press_spec_par  = press_spec_par(*,good_times)
  dens_spec = dens_spec(*,good_times)
  e_data = e_data(*,good_times)
  en_delta_data= en_delta_data(*,good_times)
  press_perp = press_perp(good_times)
  press_par = press_par(good_times)
  dens = dens(good_times)

  ; store spectra data
  y_axis_tag = 'HOPE ' + species_str(species) + '!C' + 'Perp !CEnergy (eV)'
  store_data, press_spec_name_perp, $
              data = {x:timex, y:TRANSPOSE(press_spec_perp) * 1e9, $
                      v: TRANSPOSE(e_data), dv: TRANSPOSE(en_delta_data)},$
              dlim={panel_size:2, spec:1, no_interp:1, zlog:1, ylog:1, yrange:[1, 6e4], ytitle:y_axis_tag}

  y_axis_tag = 'HOPE ' + species_str(species) + '!C' + 'Par !CEnergy (eV)'
  store_data, press_spec_name_par, $
              data = {x:timex, y:TRANSPOSE(press_spec_par) * 1e9, $
                      v: TRANSPOSE(e_data), dv: TRANSPOSE(en_delta_data)},$
              dlim={panel_size:2, spec:1, no_interp:1, zlog:1, ylog:1, yrange:[1, 6e4], ytitle:y_axis_tag}

  y_axis_tag = 'HOPE ' + species_str(species) + '!C' + 'Density !CEnergy (eV)'
  store_data, dens_spec_name, $
              data = {x:timex, y:TRANSPOSE(dens_spec), $
                      v: TRANSPOSE(e_data), dv: TRANSPOSE(en_delta_data)},$
              dlim={panel_size:2, spec:1, no_interp:1, zlog:1, ylog:1, yrange:[1, 6e4], ytitle:y_axis_tag}


  ; store data - par / perp pressure
  p_tag = sp_tag + '_' +STRCOMPRESS(string(energy(0),format = '(i7)'),/REMOVE_ALL) +'_'+ STRCOMPRESS(string(energy(1),format = '(i7)'),/REMOVE_ALL)+ '_' +'sp' +STRTRIM(species,2)
  p_tag = p_tag(0)
  y_axis_tag = 'HOPE ' + species_str(species) + '!C' + STRCOMPRESS(string(energy(0),format = '(i7)'),/REMOVE_ALL) +'_'+ STRCOMPRESS(string(energy(1),format = '(i7)'),/REMOVE_ALL) + ' (eV)' + '!CPerp Pressure (nPa)'
  store_data, p_tag+'_P_perp', $
              data = {x: timex, y: press_perp * 1e9}, $
              dlim={panel_size:2, ylog:0, yrange:[0, 0], ytitle:y_axis_tag}

  y_axis_tag = 'HOPE ' + species_str(species) + '!C' + STRCOMPRESS(string(energy(0),format = '(i7)'),/REMOVE_ALL) +'_'+ STRCOMPRESS(string(energy(1),format = '(i7)'),/REMOVE_ALL) + ' (eV)' + '!CPar Pressure (nPa)'
  store_data, p_tag + '_P_par', data = {x:  timex, y:press_par * 1e9}, $
              dlim={panel_size:2, ylog:0, yrange:[0, 0], ytitle:y_axis_tag}

  n_tag = sp_tag + '_' +STRCOMPRESS(string(energy(0),format = '(i7)'),/REMOVE_ALL) +'_'+ STRCOMPRESS(string(energy(1),format = '(i7)'),/REMOVE_ALL)+ '_' +'sp' +STRTRIM(species,2)
  y_axis_tag = 'HOPE ' + species_str(species) + '!C' + STRCOMPRESS(string(energy(0),format = '(i7)'),/REMOVE_ALL) +'_'+ STRCOMPRESS(string(energy(1),format = '(i7)'),/REMOVE_ALL) + ' (eV)' + '!CDensity (cm-3)'
  store_data, n_tag + '_dens', data = {x:  timex, y:dens}, $
              dlim={panel_size:2, ylog:1, yrange:[0, 0], ytitle:y_axis_tag}

END
