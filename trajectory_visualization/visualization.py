import os
import cv2
import pandas as pd
import numpy as np
import subprocess
import argparse

def overlay_trajectories(csv_path, video_path, output_path, 
                         video_fps = 60, trail_sec = 5.0, 
                         alpha_value = 0.6):

    trajectory_only_path = output_path.replace(".mp4", "_trajectories.mp4")

    df = pd.read_csv(csv_path)

    t_start = df["time_sec"].min()
    t_end = df["time_sec"].max()

    if set(df["id"]) != {0, 1}:
        raise ValueError(f"Expected both tracked landmarks in {csv_path}")
    times = [np.sort(df.loc[df.id == i, "time_sec"].to_numpy()) for i in (0, 1)]
    if (len(times[0]) < 2 or not np.array_equal(*times)
            or not np.allclose(np.diff(times[0]), 0.2)
            or not np.isfinite(df[["x", "y"]].to_numpy()).all()):
        raise ValueError(f"Expected matching finite tracks at 5 Hz in {csv_path}")
    df["t_local"] = df["time_sec"] - t_start

    cap = cv2.VideoCapture(video_path)
    if not cap.isOpened():
        raise OSError(f"Cannot open {video_path}. Supply both original trim videos with --video-dir.")
    if not np.isclose(cap.get(cv2.CAP_PROP_FPS), video_fps):
        raise ValueError(f"Expected a {video_fps} fps source for {video_path}")
    first_frame = round(t_start * video_fps)
    n_frames = round((t_end - t_start) * video_fps)
    if (first_frame < 0 or first_frame + n_frames > cap.get(cv2.CAP_PROP_FRAME_COUNT)
            or not cap.set(cv2.CAP_PROP_POS_FRAMES, first_frame)):
        raise ValueError(f"Source does not cover the selected interval in {csv_path}")
    width = int(cap.get(cv2.CAP_PROP_FRAME_WIDTH))
    height = int(cap.get(cv2.CAP_PROP_FRAME_HEIGHT))

    if (width, height) != (2000, 2000):
        raise ValueError("Expected 2000 x 2000 pixel recordings")
    fourcc = cv2.VideoWriter_fourcc(*"mp4v")
    out = cv2.VideoWriter(output_path, fourcc, video_fps, (width, height))
    out_traj = cv2.VideoWriter(trajectory_only_path, fourcc, video_fps, (width, height))

    if not out.isOpened() or not out_traj.isOpened():
        raise OSError(f"Cannot create video outputs for {output_path}")

    # color map
    colors = {
        0: (55, 120, 27),
        1: (138, 181, 216) 
    }

    df_ids = {i: df[df["id"] == i].sort_values("t_local") for i in df["id"].unique()}

    interp_data = {}
    frame_times = np.linspace(0, (n_frames - 1) / video_fps, n_frames)

    for id_val, df_id in df_ids.items():
        interp_x = np.interp(frame_times, df_id["t_local"], df_id["x"])
        interp_y = np.interp(frame_times, df_id["t_local"], df_id["y"])
        interp_data[id_val] = np.column_stack((interp_x, interp_y))
    
    trail_frames = int(trail_sec * video_fps)

    for frame_idx in range(n_frames):
        ret, frame = cap.read()
        if not ret:
            raise OSError(f"Missing frame {first_frame + frame_idx} in {video_path}")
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
        for id_val, coords in interp_data.items():
            id_final_overlay = last_frame.copy()
        
            all_pts = coords.astype(np.int32)
            if len(all_pts) > 1:
                cv2.polylines(id_final_overlay, [all_pts], False, colors[id_val], thickness=5)
                
            cv2.addWeighted(id_final_overlay, alpha_value, last_frame, 1 - alpha_value, 0, last_frame)

        cv2.imwrite(output_path.replace("_overlay.mp4", ".png"), last_frame)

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
            raise RuntimeError(f"Error during resizing: {e}") from e
    
    resize_video_ffmpeg(output_path, output_path.replace(".mp4", "_reduced.mp4"), 800, 800)
    resize_video_ffmpeg(trajectory_only_path, trajectory_only_path.replace(".mp4", "_reduced.mp4"), 800, 800)


# Configuration
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--video-dir", default="trajectory_visualization/original_video")
    parser.add_argument("--output-dir", default="output/video")
    args = parser.parse_args()
    os.makedirs(args.output_dir, exist_ok=True)
    for name in ("Cop_for_FM_220522_01", "Cop_for_F_220522_01"):
        csv_path = os.path.join("trajectory_visualization", name + ".csv")
        video_path = os.path.join(args.video_dir, name + "_trim.mp4")
        output_path = os.path.join(args.output_dir, name + "_overlay.mp4")
        print(f"Processing: {csv_path}...")
        overlay_trajectories(csv_path, video_path, output_path)
