import os
import cv2
import pandas as pd
import numpy as np
import subprocess
import matplotlib.pyplot as plt

def overlay_trajectories(csv_path, video_path, output_path, 
                         video_fps = 60, trail_sec = 5.0, 
                         crop = False, video_path_crop = None, alpha_value = 0.6):

    trajectory_only_path = output_path.replace(".mp4", "_trajectories.mp4")

    df = pd.read_csv(csv_path)

    t_start = df["time_sec"].min()
    t_end = df["time_sec"].max()

    # Crop video
    if(crop):
        print("crop from" + str(t_start) + " to " + str(t_end))
        video_path_crop = video_path.replace(".mp4", "_crop.mp4")
        def crop_video_ffmpeg(input_path, output_path, t_start, t_end):
            duration = t_end - t_start
            command = [
                'ffmpeg',
                '-y',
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
    out_traj = cv2.VideoWriter(trajectory_only_path, fourcc, video_fps, (width, height))

    # color map
    colors = {
        0: (55, 120, 27),
        1: (138, 181, 216) 
    }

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
        traj_frame = np.full((height, width, 3), 255, dtype=np.uint8)

        for id_val, coords in interp_data.items():
            start_idx = max(0, frame_idx - trail_frames)
            trail_pts = coords[start_idx : frame_idx + 1].astype(np.int32)
            p_now = coords[frame_idx].astype(int)
            
            id_overlay = frame.copy()
            if len(trail_pts) > 1:
                cv2.polylines(id_overlay, [trail_pts], False, colors[id_val], thickness=5)
                cv2.polylines(traj_frame, [trail_pts], False, colors[id_val], thickness=5)
            
            cv2.circle(id_overlay, tuple(p_now), 20, colors[id_val], -1)
            cv2.circle(traj_frame, tuple(p_now), 20, colors[id_val], -1)
            cv2.circle(traj_frame, [1000, 1000], 1000, (0, 0, 0), 1) 

            cv2.addWeighted(id_overlay, alpha_value, frame, 1 - alpha_value, 0, frame)

        out.write(frame)
        out_traj.write(traj_frame)
        last_frame = frame.copy()
        
    if last_frame is not None:
        final_overlay = last_frame.copy()
        for id_val, coords in interp_data.items():
            id_final_overlay = last_frame.copy()
        
            all_pts = coords.astype(np.int32)
            if len(all_pts) > 1:
                cv2.polylines(id_final_overlay, [all_pts], False, colors[id_val], thickness=5)
                
            cv2.addWeighted(id_final_overlay, alpha_value, last_frame, 1 - alpha_value, 0, last_frame)

        cv2.imwrite(csv_path.replace("csv", "png"), last_frame)

    cap.release()
    out.release()
    out_traj.release()
    
    def resize_video_ffmpeg(input_path, output_path, target_width, target_height):
        command = [
            'ffmpeg',
            '-y',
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
    
    resize_video_ffmpeg(output_path, output_path.replace(".mp4", "_reduced.mp4"), 800, 800)
    resize_video_ffmpeg(trajectory_only_path, trajectory_only_path.replace(".mp4", "_reduced.mp4"), 800, 800)


# Configuration
video_fps = 60
trail_sec = 5.0
fold_path = "trajectory_visualization/"

# List of CSV files to process
csv_files = [
    "Cop_for_FM_220522_01.csv",
    "Cop_for_F_220522_01.csv"
]

video_files = [
    "original_video/Cop_for_FM_220522_01_trim.mp4",
    "original_video/Cop_for_F_220522_01_trim.mp4"
]

for i in range(len(csv_files)):
    csv_path = os.path.join(fold_path, csv_files[i])
    video_path = os.path.join(fold_path, video_files[i])
    output_path = csv_path.replace(".csv", "_overlay.mp4")    
    print(f"Processing: {csv_path}...")
    overlay_trajectories(csv_path = csv_path, video_path = video_path, output_path = output_path, crop=True)


