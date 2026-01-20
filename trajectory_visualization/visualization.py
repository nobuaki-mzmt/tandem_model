import cv2
import pandas as pd
import numpy as np
import subprocess
import matplotlib.pyplot as plt

def overlay_trajectories(csv_path, video_path, video_path_crop, output_path, 
                         video_fps = 60, trail_sec = 5.0, crop = False):

    df = pd.read_csv(csv_path)

    t_start = df["time_sec"].min()
    t_end = df["time_sec"].max()

    # Crop video
    if(crop):
        def crop_video_ffmpeg(input_path, output_path, t_start, t_end):
            duration = t_end - t_start
            command = [
                'ffmpeg',
                '-ss', str(t_start),
                '-i', input_path,
                '-t', str(duration),
                '-c', 'copy',
                output_path
            ]
            try:
                subprocess.run(command, check=True)
                print(f"Successfully cropped video: {output_path}")
            except subprocess.CalledProcessError as e:
                print(f"An error occurred: {e}")

        crop_video_ffmpeg(video_path, video_path_crop, t_start, t_end)

    df["t_local"] = df["time_sec"] - t_start

    cap = cv2.VideoCapture(video_path_crop)
    width = int(cap.get(cv2.CAP_PROP_FRAME_WIDTH))
    height = int(cap.get(cv2.CAP_PROP_FRAME_HEIGHT))

    fourcc = cv2.VideoWriter_fourcc(*"mp4v")
    out = cv2.VideoWriter(output_path, fourcc, video_fps, (width, height))

    # color map
    cmap = plt.get_cmap('viridis')
    unique_ids = df["id"].unique()
    colors = {}
    alpha_value = 0.7
    for i, id_val in enumerate(unique_ids):
        rgba = cmap((1-i)/1) # 0 to 1
        colors[id_val] = (int(rgba[2]*255), int(rgba[1]*255), int(rgba[0]*255)) # scale to 0-255 and convert to BGR


    df_ids = {i: df[df["id"] == i].sort_values("t_local") for i in df["id"].unique()}

    n_frames = int((t_end - t_start) * video_fps)

    interp_data = {}
    frame_times = np.linspace(0, (n_frames - 1) / video_fps, n_frames)

    for id_val, df_id in df_ids.items():
        interp_x = np.interp(frame_times, df_id["t_local"], df_id["x"])
        interp_y = np.interp(frame_times, df_id["t_local"], df_id["y"])
        interp_data[id_val] = np.column_stack((interp_x, interp_y))

        
    trail_frames = int(trail_sec * video_fps)

    for frame_idx in range(n_frames):
        ret, frame = cap.read()
        if not ret: break

        for id_val, coords in interp_data.items():
            
            id_overlay = frame.copy()
            start_idx = max(0, frame_idx - trail_frames)
            trail_pts = coords[start_idx : frame_idx + 1].astype(np.int32)
            if len(trail_pts) > 1:
                cv2.polylines(id_overlay, [trail_pts], False, colors[id_val], thickness=5)
            
            p_now = coords[frame_idx].astype(int)
            cv2.circle(id_overlay, tuple(p_now), 20, colors[id_val], -1)

            cv2.addWeighted(id_overlay, alpha_value, frame, 1 - alpha_value, 0, frame)

        out.write(frame)
        last_frame = frame.copy()
        
    if last_frame is not None:
        final_overlay = last_frame.copy()
        for id_val, coords in interp_data.items():
            id_final_overlay = last_frame.copy()
        
            all_pts = coords.astype(np.int32)
            if len(all_pts) > 1:
                cv2.polylines(id_final_overlay, [all_pts], False, colors[id_val], thickness=5)
                
            cv2.addWeighted(id_final_overlay, alpha_value, last_frame, 1 - alpha_value, 0, last_frame)

        cv2.imwrite(fold_path + "Cop_for_FM_220522_01_last_frame_overlay.png", last_frame)

    cap.release()
    out.release()

fold_path = "trajectory_visualization/"
csv_path = fold_path + "Cop_for_FM_220522_01_1990-2044.csv"
video_path = fold_path + "Cop_for_FM_220522_01_trim.mp4"
video_path_crop = fold_path + "Cop_for_FM_220522_01_1990-2044.mp4"
output_path = fold_path + "Cop_for_FM_220522_01_overlay.mp4"

video_fps = 60
trail_sec = 5.0

overlay_trajectories(csv_path, video_path, video_path_crop, output_path)

import subprocess

def resize_video_ffmpeg(input_path, output_path, target_width, target_height):
    command = [
        'ffmpeg',
        '-i', input_path,
        '-vf', f'scale={target_width}:{target_height}',
        '-c:v', 'libx264',  # Re-encoding
        '-crf', '18',       # Quality setting (0-51, lower is better quality)
        '-preset', 'veryfast', 
        '-an',              # No audio
        #'-c:a', 'copy',     # Keep the original audio without re-encoding
        output_path
    ]
    try:
        subprocess.run(command, check=True)
        print(f"Video resized successfully to {target_width}x{target_height}")
    except subprocess.CalledProcessError as e:
        print(f"Error during resizing: {e}")

resize_video_ffmpeg(fold_path+"Cop_for_FM_220522_01_overlay.mp4", fold_path+"Cop_for_FM_220522_01_overlay_reduced.mp4", 800, 800)