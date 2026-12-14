import os
import pathlib
from nipype.interfaces.base import (
    traits, TraitedSpec, BaseInterfaceInputSpec,
    File, BaseInterface
)
from nipype.pipeline import engine as pe
from nipype.interfaces import utility as niu

def init_bold_hmc_wf(opts, output_folder, name='bold_hmc_wf'):
    # hmc_wf_head_start
    """
    This workflow estimates motion during fMRI acquisition. To do so, each EPI frame is registered to a volumetric 
    target reference image with a rigid registration. 
    This results in the measurement of 3 Euler angles in radians and 3 translations in mm (from ITK's 
    Euler3DTransform https://itk.org/Doxygen/html/classitk_1_1Euler3DTransform.html) at each time frame, which are 
    then stored into an output CSV file.

    Command line interface parameters:
        --HMC_level {1,2,3,4}
                                Select a level of stringence for the framewise registration (the higher the level, the 
                                more stringent it is).
                                (default: 2)

    Workflow:
        parameters
            opts: command line interface parameters

        inputs
            bold_file: Nifti file with EPI timeseries to realign
            ref_image: the 3D image target for realignment

        outputs
            motcorr_params: CSV file which contains all translation and rotation parameters
    """
    # hmc_wf_head_end

    workflow = pe.Workflow(name=name)
    inputnode = pe.Node(niu.IdentityInterface(fields=['bold_file', 'ref_image', 'name_source']),
                        name='inputnode')
    outputnode = pe.Node(
        niu.IdentityInterface(
            fields=['motcorr_params', 'hmc_qc_csv']),
        name='outputnode')

    # Head motion correction (hmc)
    n_procs=int(os.environ['RABIES_ITK_NUM_THREADS'])
    motion_estimation = pe.Node(sitkMotionCorr(level=opts.HMC_level,rabies_data_type=opts.data_type),
                         name='motion_correction', mem_gb=1.1*opts.scale_min_memory, n_procs=n_procs)
    motion_estimation.plugin_args = {
        'qsub_args': f'-pe smp {str(3*opts.min_proc)}', 'overwrite': True}
    
    workflow.connect([
        (inputnode, motion_estimation, [('ref_image', 'ref_file'),
                                        ('bold_file', 'in_file')]),
        (motion_estimation, outputnode, [
         ('csv_params', 'motcorr_params')]),
    ])

    if opts.hmc_qc_report['apply']:
         # multiply mem_gb 20X because there is massive RAM overload with this node
        hmc_qc_node = pe.Node(HMC_QC(fps=opts.hmc_qc_report['fps'], figure_format=opts.figure_format),
                            name='hmc_qc_node', mem_gb=1.1*opts.scale_min_memory*20, n_procs=n_procs)
        # the figure and video are written directly in the QC report folder, with a README describing them
        motion_QC_dir = output_folder+'/preprocess_QC_report/motion_QC/'
        hmc_qc_node.inputs.out_dir = motion_QC_dir
        write_hmc_qc_readme(opts, motion_QC_dir)

        workflow.connect([
            (inputnode, hmc_qc_node, [('ref_image', 'ref_file'),
                                            ('bold_file', 'in_file'),
                                            ('name_source', 'name_source')]),
            (motion_estimation, hmc_qc_node, [
            ('csv_params', 'csv_params')]),
            (hmc_qc_node, outputnode, [
                ('out_csv', 'hmc_qc_csv'),
            ]),
        ])

    return workflow


class sitkMotionCorrInputSpec(BaseInterfaceInputSpec):
    in_file = File(exists=True, mandatory=True, desc='input BOLD time series')
    ref_file = File(exists=True, mandatory=True,
                    desc='ref file to realignment time series')
    level = traits.Int(desc="Select a level from 1 to 4, where each level is more stringent registration.")
    rabies_data_type = traits.Int(mandatory=True,
                                  desc="Integer specifying SimpleITK data type.")


class sitkMotionCorrOutputSpec(TraitedSpec):
    csv_params = File(
        exists=True, desc="csv files with the 6-parameters rigid body transformations")


class sitkMotionCorr(BaseInterface):
    """
    This interface performs motion realignment using simpleitk_timeseries_motion_correction. It takes a reference volume to which
    EPI volumes from the input 4D file are realigned based on a Rigid registration.
    """

    input_spec = sitkMotionCorrInputSpec
    output_spec = sitkMotionCorrOutputSpec

    def _run_interface(self, runtime):

        n_procs = int(os.environ['RABIES_ITK_NUM_THREADS']) if "RABIES_ITK_NUM_THREADS" in os.environ else os.cpu_count() # default to number of CPUs
        import SimpleITK as sitk
        from simpleitk_timeseries_motion_correction.motion import framewise_register_pair, write_transforms_to_csv
        moving = self.inputs.in_file
        ref_file = self.inputs.ref_file
        level = self.inputs.level
        filename_split = pathlib.Path(moving).name.rsplit(".nii")
        output_prefix = os.path.abspath(
            f'{filename_split[0]}_')

        transforms = framewise_register_pair(
            moving, 
            ref_file, 
            level=level, 
            interpolation=sitk.sitkBSpline5, 
            max_workers=n_procs)
        
        csv_param_file = output_prefix + f"moco.csv"
        write_transforms_to_csv(transforms, csv_param_file)
        setattr(self, 'csv_params', csv_param_file)

        return runtime

    def _list_outputs(self):
        return {'csv_params': getattr(self, 'csv_params')}


class EstimateMotionParamsInputSpec(BaseInterfaceInputSpec):
    motcorr_params = File(exists=True, mandatory=True,
                       desc="CSV file with the 6 rigid body parameters")
    boldspace_bold = File(exists=True, mandatory=True,
                      desc="BOLD image in its original space.")
    boldspace_brain_mask = File(exists=True, mandatory=True,
                      desc="Brain mask in the BOLD space.")


class EstimateMotionParamsOutputSpec(TraitedSpec):
    motion_params_csv = traits.File(desc="CSV file of motion parameters")
    FD_csv = traits.File(desc="CSV file with global framewise displacement.")


class EstimateMotionParams(BaseInterface):
    # motion_param_head_start
    """
    This interface generates estimations of framewise displacement, together with
    the expansion of the 6 motion parameters to include derivatives and squared parameters (Friston 24).
    Framewise displacement are computed within as follows:
        1. For each timepoint, the 3 Euler rotations and translations are converted to an affine matrix
        2. For each voxel within a brain mask representing the referential space post-motion realignment,
           the inverse transform is applied to generate a point pre-motion realignment.
        3. For framewise displacement, the distance is measured between the pre-correction points generated 
           from the current and the previous timeframe. Distance is measured in mm with the Euclidean distance.
    """
    # motion_param_head_end

    input_spec = EstimateMotionParamsInputSpec
    output_spec = EstimateMotionParamsOutputSpec

    def _run_interface(self, runtime):
        import numpy as np
        import os
        import pathlib  # Better path manipulation
        from simpleitk_timeseries_motion_correction.framewise_displacement import calculate_framewise_displacement

        filename_split = pathlib.Path(self.inputs.boldspace_bold).name.rsplit(".nii")

        FD_csv = os.path.abspath(f"{filename_split[0]}_FD_file.csv")
        calculate_framewise_displacement(mask_file=self.inputs.boldspace_brain_mask, csv_file=self.inputs.motcorr_params, output_csv=FD_csv, verbose=False)

        motion_24,motion_24_header = motion_24_params(self.inputs.motcorr_params)
        # write into a .csv
        import pandas as pd
        df = pd.DataFrame(motion_24)
        df.columns = motion_24_header
        motion_params_csv = os.path.abspath(f"{filename_split[0]}_motion_params.csv")
        df.to_csv(motion_params_csv)

        setattr(self, 'FD_csv', FD_csv)
        setattr(self, 'motion_params_csv', motion_params_csv)

        return runtime

    def _list_outputs(self):
        return {'motion_params_csv': getattr(self, 'motion_params_csv'),
                'FD_csv': getattr(self, 'FD_csv')}


def motion_24_params(movpar_csv):
    '''
    motioncorr_24params: 6 head motion parameters, their temporal derivative, and the 12 corresponding squared items (Friston et al. 1996, Magn. Reson. Med.)
    '''
    import numpy as np
    import pandas as pd
    MOCO_df = pd.read_csv(movpar_csv)
    rigid_params = np.array([MOCO_df[param].values for param in ['EulerX','EulerY','EulerZ','TransX','TransY','TransZ']]).T

    rotations = rigid_params[:,:3] # rotations are listed first
    translations = rigid_params[:,3:] # translations are last

    movpar = np.zeros([np.size(rigid_params, 0), 24])
    movpar[:, :3] = translations # add rotations first
    movpar[:, 3:6] = rotations # rotations second
    for i in range(6):
        # Compute temporal derivative as difference between two neighboring points
        movpar[0, 6+i] = 0
        movpar[1:, 6+i] = movpar[1:, i]-movpar[:-1, i]
        # add the squared coefficients
        movpar[:, 12+i] = movpar[:, i]**2
        movpar[:, 18+i] = movpar[:, 6+i]**2

    motion_24_header = ['mov1', 'mov2', 'mov3', 'rot1', 'rot2', 'rot3', 'mov1_der', 'mov2_der', 'mov3_der', 'rot1_der', 'rot2_der', 'rot3_der',
                    'mov1^2', 'mov2^2', 'mov3^2', 'rot1^2', 'rot2^2', 'rot3^2', 'mov1_der^2', 'mov2_der^2', 'mov3_der^2', 'rot1_der^2', 'rot2_der^2', 'rot3_der^2']

    return movpar,motion_24_header


class HMC_QCInputSpec(BaseInterfaceInputSpec):
    in_file = File(exists=True, mandatory=True, desc='input BOLD time series')
    ref_file = File(exists=True, mandatory=True,
                    desc='ref file to realignment time series')
    csv_params = File(
        exists=True, desc="csv files with the 6-parameters rigid body transformations")
    fps = traits.Int(default=10,
        desc="Frames per second for the video.")
    figure_format = traits.Str(default='png',
        mandatory=True, exists=True, desc="png or svg")
    name_source = File(exists=True, mandatory=True, desc='Reference file for naming the outputs.')
    out_dir = traits.Str(mandatory=True,
        desc="Folder where the QC figure and video are written, in the hmc_qc_fig/ and hmc_qc_video/ subfolders.")


class HMC_QCOutputSpec(TraitedSpec):
    out_figure = File(exists=True, desc="Output figure for QC visualization.")
    out_csv = File(exists=True, desc="Output CSV saving certain derivatives.")
    video_file = File(exists=True, desc="Output video showing timeseries pre/post correction.")


class HMC_QC(BaseInterface):
    """
    This interface pairs with the outputs from the head motion correction interface to generative a qualitative report
    that evaluate the performance of the correction.
    """

    input_spec = HMC_QCInputSpec
    output_spec = HMC_QCOutputSpec

    def _run_interface(self, runtime):
        import pandas as pd
        from simpleitk_timeseries_motion_correction.create_animation import main
        filename = pathlib.Path(self.inputs.name_source).name.rsplit(".nii")[0]
        fig_dir = os.path.join(self.inputs.out_dir, 'hmc_qc_fig')
        video_dir = os.path.join(self.inputs.out_dir, 'hmc_qc_video')
        os.makedirs(fig_dir, exist_ok=True)
        os.makedirs(video_dir, exist_ok=True)
        figure_path = os.path.join(fig_dir, f'{filename}_HMC_QC.{self.inputs.figure_format}')
        video_file = os.path.join(video_dir, f'{filename}_HMC.webp')
        # the CSV stays in the node directory, and is saved by the motion datasink
        csv_path = os.path.abspath(f'{filename}_derivatives.csv')

        n_procs = int(os.environ['RABIES_ITK_NUM_THREADS']) if "RABIES_ITK_NUM_THREADS" in os.environ else os.cpu_count() # default to number of CPUs

        print('Calculating HMC derivatives for QC visualization...')
        img_preHMC, img_postHMC, derivatives_dict = HMC_derivatives(self.inputs.in_file, self.inputs.ref_file, self.inputs.csv_params, get_R2=False, n_procs=n_procs)

        print('Creating video pre/post HMC...')
        # write .webp file
        main(input_img=img_preHMC, 
             output_file=video_file, 
             additional_input_imgs=[img_postHMC], 
             labels=['Before correction', 'After correction'], 
             scale=2.0,
             fps=self.inputs.fps,
             percentile_range=(1, 99),
             framewise_scaling=False) # a single intensity range across frames and rows, so that intensity changes remain visible
        del img_preHMC, img_postHMC

        # save some outputs to .csv
        key_l = ['DVARS_preHMC', 'DVARS_postHMC', 'mse_preHMC', 'mse_postHMC']
        pd.DataFrame(np.array([derivatives_dict[key].flatten() for key in key_l]).T, columns=key_l).to_csv(csv_path)

        print('Creating QC figure...')
        fig = plot_motion_QC(derivatives_dict, self.inputs.ref_file, plot_R2=False)
        fig.savefig(figure_path, bbox_inches='tight')

        setattr(self, 'out_figure', figure_path)
        setattr(self, 'out_csv', csv_path)
        setattr(self, 'video_file', video_file)

        return runtime

    def _list_outputs(self):
        return {'out_figure': getattr(self, 'out_figure'),
                'out_csv': getattr(self, 'out_csv'),
                'video_file': getattr(self, 'video_file'),
                }


#############FUNCTIONS FOR HMC QC
def write_hmc_qc_readme(opts, out_dir):
    '''
    Writes a README.txt in out_dir describing the HMC QC outputs, including the preprocessing steps which determine
    the EPI timeseries evaluated (the EPI used for registration). Called when building the workflow.
    '''
    steps = []
    if opts.remove_dummy:
        steps.append("dummy scans were detected and removed (--remove_dummy)")
    if opts.despiking['apply']:
        if opts.despiking['smoothing_sigma'] is None:
            detection = "detected voxelwise"
        else:
            detection = f"detected on timeseries smoothed in-plane (sigma={opts.despiking['smoothing_sigma']}mm)"
        steps.append(f"temporal spikes were {detection}, and voxel-frames deviating by\n"
                     f"    {opts.despiking['threshold']} standard deviations or more were replaced by linear interpolation\n"
                     "    in time (--despiking)")
    if opts.log_transform['bold']:
        steps.append("intensities were log transformed, log10(x+1) (--log_transform)")
    if len(steps) == 0:
        steps_text = "  - none: the EPI is the input timeseries, after the initial input formatting\n"
    else:
        steps_text = ''.join([f"  - {step}\n" for step in steps])

    if opts.despiking['apply'] and opts.despiking['for_reg_only']:
        output_note = ("Since --despiking for_reg_only=true, the preprocessed output timeseries were NOT despiked, unlike the\n"
                       "EPI shown here.\n")
    else:
        output_note = ""
    if opts.log_transform['bold']:
        intensity_note = ("Intensities are in log units: the preprocessed output timeseries retain the original intensities,\n"
                          "and DVARS, mean square error and standard deviation values are in log units.\n")
    else:
        intensity_note = ""

    readme = f"""Head motion correction (HMC) QC report
=====================================

Generated with --hmc_qc_report apply=true (HMC_level={opts.HMC_level}). One file per scan in each subfolder.

EPI evaluated
-------------
The report evaluates the EPI timeseries used for head motion estimation (the same timeseries used to generate the
reference EPI), which may differ from the preprocessed output timeseries. The following preprocessing steps were
applied to it, in this order:
{steps_text}{output_note}{intensity_note}
"Before correction" timeseries: to avoid biasing the comparison with interpolation smoothing, the timeseries is not
the raw EPI. It is the corrected timeseries resampled back to the original frame positions, with the inverse of the
estimated transforms, so that both the "before" and "after" timeseries went through interpolation.
"After correction" timeseries: each frame resampled onto the reference EPI with the estimated rigid transform.

hmc_qc_video/
-------------
A .webp video per scan, showing orthogonal slices (sagittal, coronal, axial) through the center of mass of the first
frame, at {opts.hmc_qc_report['fps']} frames per second. Top row: before correction; bottom row: after correction.
The frame number is shown at the bottom right. All frames and rows share a single intensity scale (from the 1st to
99th percentiles of the displayed voxels, with values outside clipped), so that intensity changes across frames,
such as signal spikes, remain visible.

hmc_qc_fig/
-----------
A figure per scan, with:
  - Translations: the 3 estimated translations (mm) at each frame
  - Rotations: the 3 estimated Euler angles (radians) at each frame
  - DVARS: root mean square of the voxelwise intensity change between consecutive frames, before and after
    correction
  - Difference relative to reference volume: mean square error between each frame and the reference EPI, before and
    after correction
  - Reference image: the reference EPI targeted by the realignment
  - Temporal standard deviation: voxelwise standard deviation over time, before and after correction. Residual motion
    appears as high values along tissue edges.

The DVARS and mean square error timecourses are also saved as a CSV in motion_datasink/hmc_qc_csv/.
"""
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, 'README.txt'), 'w') as f:
        f.write(readme)

import numpy as np
import SimpleITK as sitk
from rabies.utils import copyInfo_3DImage

def cosine_similarity(X,Y): 
    X_ = X.copy()
    X_ /= np.sqrt((X_ ** 2).sum(axis=0)) # first normalize from l2-norm
    Y_ = Y.copy()
    Y_ /= np.sqrt((Y_ ** 2).sum(axis=0)) # first normalize from l2-norm
    
    Sc = (X_.T.dot(Y_)) # then derive vector product across columns
    return Sc


def get_SD(img):
    array = sitk.GetArrayViewFromImage(img) # view of the image buffer, avoids a copy of the timeseries
    std = array.std(axis=0)
    del array
    std_image = copyInfo_3DImage(
        sitk.GetImageFromArray(std, isVector=False), img)
    return std_image


def get_motion_R2(timeseries_img, translations,rotations):
    from rabies.analysis_pkg.analysis_math import closed_form
    timeseries_4d = sitk.GetArrayFromImage(timeseries_img)
    timeseries = timeseries_4d.reshape(timeseries_4d.shape[0],-1).astype(float)
    confounds_array = np.concatenate((translations,rotations), axis=1)
    
    X=confounds_array-confounds_array.mean(axis=0)
    Y=timeseries-timeseries.mean(axis=0)
    res = Y-X.dot(closed_form(X,Y))
    R2_spatial = 1-(res.var(axis=0)/Y.var(axis=0))

    R2_img = sitk.GetImageFromArray(R2_spatial.reshape(timeseries_4d.shape[1:]))
    R2_img = copyInfo_3DImage(R2_img, timeseries_img)
    return R2_img


def framewise_HMC_metrics(img, ref_img_array, get_cosine=False):
    """
    Computes, for each volume of a 4D SITK image, the mean square error relative to the reference volume, the DVARS,
    and optionally the cosine distance to the reference. Volumes are read one at a time from a view of the image
    buffer (no copy of the timeseries), and each computation is done in float64 on a single volume.

    Returns mse (shape (T,)), DVARS (shape (T,), first value is NaN) and D_Sc (shape (T,), or None).
    """
    timeseries_view = sitk.GetArrayViewFromImage(img) # (t, z, y, x) view, only valid while img exists
    num_volumes = timeseries_view.shape[0]
    mse = np.zeros(num_volumes)
    DVARS = np.zeros(num_volumes)
    D_Sc = np.zeros(num_volumes) if get_cosine else None
    if get_cosine:
        ref_norm = np.sqrt((ref_img_array ** 2).sum())

    prev_vol = None
    for t in range(num_volumes):
        vol = timeseries_view[t].flatten().astype(float)
        mse[t] = np.mean((vol - ref_img_array)**2) # mean square error
        if get_cosine:
            D_Sc[t] = 1-vol.dot(ref_img_array)/(np.sqrt((vol ** 2).sum())*ref_norm)
        if prev_vol is not None:
            DVARS[t] = np.sqrt(np.mean((vol - prev_vol)**2))
        prev_vol = vol
    DVARS[0] = None # first index is not sensible, as in rabies.confound_correction_pkg.utils.get_DVARS
    del timeseries_view
    return mse, DVARS, D_Sc


def HMC_derivatives(in_img, in_ref, motcorr_params_file, n_procs=1, get_R2=False, get_cosine=False):
    import pandas as pd
    from simpleitk_timeseries_motion_correction.apply_transforms import read_transforms_from_csv, framewise_resample_volume

    # the input can be either a nifti file or an SITK image
    if isinstance(in_img, sitk.Image):
        img_preHMC = in_img
    elif os.path.isfile(in_img):
        img_preHMC = sitk.ReadImage(in_img)
    else:
        raise ValueError(f"in_img must be an SITK image or valid file path. Got: {in_img}")
    if isinstance(in_ref, sitk.Image):
        ref_img = in_ref
    elif os.path.isfile(in_ref):
        ref_img = sitk.ReadImage(in_ref)
    else:
        raise ValueError(f"in_ref must be an SITK image or valid file path. Got: {in_ref}")        
    del in_img, in_ref

    # prepare timeseries post-correction
    transforms = read_transforms_from_csv(motcorr_params_file)
    img_postHMC = framewise_resample_volume(
            img_preHMC, 
            ref_img, 
            transforms, 
            interpolation=sitk.sitkLinear, 
            clip_negative=True,
            extrapolator=False,
            max_workers=n_procs,
            )

    # resample timeseries back to pre-correction, to generate a 'smoothed' version
    # of the original timeseries so that interpolation does not bias the metrics below 
    transforms_inverse = [tf.GetInverse() for tf in transforms]
    ref_img_ = img_preHMC[:,:,:,0] # take a volume as reference grid
    img_preHMC = framewise_resample_volume(
            img_postHMC, 
            ref_img_, 
            transforms_inverse, 
            interpolation=sitk.sitkLinear, 
            clip_negative=True,
            extrapolator=False,
            max_workers=n_procs,
            )
    
    df = pd.read_csv(motcorr_params_file)
    translations = np.array([df[par] for par in ['TransX', 'TransY', 'TransZ']]).T
    rotations = np.array([df[par] for par in ['EulerX', 'EulerY', 'EulerZ']]).T

    # the metrics are computed one volume at a time, from a view of the SITK image buffer, to avoid
    # holding (or creating temporaries of) full copies of the timeseries, which made this node very RAM-intensive
    ref_img_array = sitk.GetArrayFromImage(ref_img).flatten().astype(float)
    mse_preHMC, DVARS_preHMC, D_Sc_preHMC = framewise_HMC_metrics(img_preHMC, ref_img_array, get_cosine=get_cosine)
    mse_postHMC, DVARS_postHMC, D_Sc_postHMC = framewise_HMC_metrics(img_postHMC, ref_img_array, get_cosine=get_cosine)
    del ref_img_array

    img_preHMC_SD = get_SD(img_preHMC)
    img_postHMC_SD = get_SD(img_postHMC)

    img_preHMC_R2 = get_motion_R2(img_preHMC, translations,rotations) if get_R2 else None
    img_postHMC_R2 = get_motion_R2(img_postHMC, translations,rotations) if get_R2 else None

    derivatives_dict = {'translations':translations, 'rotations':rotations, 
            'D_Sc_preHMC':D_Sc_preHMC, 'D_Sc_postHMC':D_Sc_postHMC,'mse_preHMC':mse_preHMC, 'mse_postHMC':mse_postHMC, 'DVARS_preHMC':DVARS_preHMC, 'DVARS_postHMC':DVARS_postHMC, 
            'img_preHMC_SD':img_preHMC_SD, 'img_postHMC_SD':img_postHMC_SD, 'img_preHMC_R2':img_preHMC_R2, 'img_postHMC_R2':img_postHMC_R2}

    return img_preHMC, img_postHMC, derivatives_dict


def plot_motion_QC(derivatives_dict, ref_file, plot_R2=False):
    import matplotlib.pyplot as plt
    from rabies.visualization import plot_3d, otsu_scaling
    from matplotlib.gridspec import GridSpec
    nrows = 7
    if plot_R2:
        nrows +=3

    fig = plt.figure(figsize=(8*2,2*nrows), constrained_layout=True)
    gs = GridSpec(nrows, 3, figure=fig)
        
    ###PLOT timecourses
    ax_fused_l = [fig.add_subplot(gs[i, 0:3]) for i in range(4)]
    
    ax=ax_fused_l[0]
    ax.plot(derivatives_dict['translations'])
    ax.set_ylabel('mm', fontsize=15, color='white')
    ax.set_title('Translations', fontsize=20, color='white')
    ax.tick_params(labelsize=15)
    
    ax=ax_fused_l[1]
    ax.plot(derivatives_dict['rotations'])
    ax.set_ylabel('Euler angle (radians)', fontsize=15, color='white')
    ax.set_title('Rotations', fontsize=20, color='white')
    ax.tick_params(labelsize=15)
    
    ax=ax_fused_l[2]
    ax.plot(derivatives_dict['DVARS_preHMC'])
    ax.plot(derivatives_dict['DVARS_postHMC'])
    ax.set_ylabel('DVARS', fontsize=15, color='white')
    ax.set_title('DVARS', fontsize=20, color='white')
    ax.legend(['Before correction','After correction'], loc="upper right", fontsize=12)
    ax.tick_params(labelsize=15)
    
    ax=ax_fused_l[3]
    ax.plot(derivatives_dict['mse_preHMC'])
    ax.plot(derivatives_dict['mse_postHMC'])
    ax.set_ylabel('Mean square error', fontsize=15, color='white')
    ax.set_title('Difference relative to reference volume', fontsize=20, color='white')
    ax.legend(['Before correction','After correction'], loc="upper right", fontsize=12)
    ax.tick_params(labelsize=15)
    
    ###PLOT REFERENCE
    nrow=4
    ax_3d = [fig.add_subplot(gs[nrow+i, 0]) for i in range(3)]
    ax_3d[0].set_title('Reference image', fontsize=20, color='white')
    cbar_list = plot_3d(ax_3d,otsu_scaling(ref_file),fig=fig,vmin=0,vmax=1,cmap='gray', cbar=False)

    ###PLOT SD
    SD_array = sitk.GetArrayFromImage(derivatives_dict['img_preHMC_SD']).flatten()
    SD_array.sort()
    std_vmax=SD_array[int(len(SD_array)*0.99)]
    
    ax_3d = [fig.add_subplot(gs[nrow+i, 1]) for i in range(3)]
    ax_3d[0].set_title('Temporal standard deviation\n(before correction)', fontsize=20, color='white')
    cbar_list = plot_3d(ax_3d,derivatives_dict['img_preHMC_SD'],fig=fig,vmin=0,vmax=std_vmax,cmap='inferno', cbar=True)
    for cbar in cbar_list:
        cbar.ax.tick_params(labelsize=15)
    
    ax_3d = [fig.add_subplot(gs[nrow+i, 2]) for i in range(3)]
    ax_3d[0].set_title('Temporal standard deviation\n(after correction)', fontsize=20, color='white')
    cbar_list = plot_3d(ax_3d,derivatives_dict['img_postHMC_SD'],fig=fig,vmin=0,vmax=std_vmax,cmap='inferno', cbar=True)
    for cbar in cbar_list:
        cbar.ax.tick_params(labelsize=15)
    
    if plot_R2:
        nrow+=3

        ax_3d = [fig.add_subplot(gs[nrow+i, 0]) for i in range(3)]
        ax_3d[0].set_title('Reference image', fontsize=20, color='white')
        cbar_list = plot_3d(ax_3d,otsu_scaling(ref_file),fig=fig,vmin=0,vmax=1,cmap='gray', cbar=False)
        
        ax_3d = [fig.add_subplot(gs[nrow+i, 1]) for i in range(3)]
        ax_3d[0].set_title('R2 from 6 motion parameters\n(before correction)', fontsize=20, color='white')
        cbar_list = plot_3d(ax_3d,derivatives_dict['img_preHMC_R2'],fig=fig,vmin=0,vmax=1,cmap='inferno', cbar=True)
        for cbar in cbar_list:
            cbar.ax.tick_params(labelsize=15)
        
        ax_3d = [fig.add_subplot(gs[nrow+i, 2]) for i in range(3)]
        ax_3d[0].set_title('R2 from 6 motion parameters\n(after correction)', fontsize=20, color='white')
        cbar_list = plot_3d(ax_3d,derivatives_dict['img_postHMC_R2'],fig=fig,vmin=0,vmax=1,cmap='inferno', cbar=True)
        for cbar in cbar_list:
            cbar.ax.tick_params(labelsize=15)
        
    return fig