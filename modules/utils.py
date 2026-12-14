import logging
import subprocess
import os
import sys
import shutil
import yaml

class PipelineError(Exception):
    pass

def setup_logging(log_file_path, level=logging.INFO):
    root_logger = logging.getLogger()
    if root_logger.hasHandlers():
        root_logger.handlers.clear()
    
    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(module)s: %(message)s",
        handlers=[
            logging.FileHandler(log_file_path, mode='a'),
            logging.StreamHandler(sys.stdout)
        ]
    )
    logging.info("Logging setup complete. Outputting to %s", log_file_path)

def run_command(cmd_list, step_name, output_dir, log_stdout=True, log_stderr=True, shell=False, check=True):
    logging.info("Running step: %s", step_name)
    logging.info("Command: %s", ' '.join(map(str, cmd_list)) if isinstance(cmd_list, list) else cmd_list)
    
    stdout_path = os.path.join(output_dir, f"{step_name.replace(' ', '_').lower()}.stdout.log")
    stderr_path = os.path.join(output_dir, f"{step_name.replace(' ', '_').lower()}.stderr.log")

    try:
        with open(stdout_path, 'w') as f_stdout, open(stderr_path, 'w') as f_stderr:
            process = subprocess.Popen(
                cmd_list,
                stdout=f_stdout if log_stdout else subprocess.PIPE,
                stderr=f_stderr if log_stderr else subprocess.PIPE,
                text=True,
                shell=shell,
                cwd=output_dir
            )
            
            stdout, stderr = process.communicate()

            if process.returncode != 0 and check:
                error_msg = f"Error in step: {step_name}. Command failed with exit code {process.returncode}."
                if not log_stderr and stderr:
                    error_msg += f"\nStderr: {stderr.strip()}"
                elif log_stderr:
                     error_msg += f"\nSee error log: {stderr_path}"
                logging.error(error_msg)
                raise PipelineError(error_msg)
            
            logging.info("Successfully completed step: %s", step_name)
            return stdout if not log_stdout else None, stderr if not log_stderr else None

    except FileNotFoundError as e:
        cmd_executable = cmd_list[0] if isinstance(cmd_list, list) else cmd_list.split()[0]
        logging.error("Command not found: %s. Ensure the tool is installed and in PATH.", cmd_executable)
        raise PipelineError(f"Command not found: {cmd_executable}. {e}")
    except Exception as e:
        logging.error("An unexpected error occurred during command execution for step %s: %s", step_name, e)
        raise PipelineError(f"Step {step_name} failed: {e}")


def check_file_exists(file_path, step_name="file check", allow_empty=False):
    if not os.path.exists(file_path):
        msg = f"Required file not found for {step_name}: {file_path}"
        logging.error(msg)
        raise PipelineError(msg)
    if not allow_empty and os.path.getsize(file_path) == 0:
        msg = f"File is empty for {step_name}: {file_path}"
        logging.error(msg)
        raise PipelineError(msg)
    logging.debug("File check passed for %s: %s", step_name, file_path)
    return True

def get_tool_path(tool_name, config):
    return config.get('tool_paths', {}).get(tool_name, tool_name)

def load_config(config_file):
    try:
        with open(config_file, 'r') as f:
            config = yaml.safe_load(f)
        logging.info("Configuration file loaded successfully from %s", config_file)
        return config
    except FileNotFoundError:
        logging.error("Configuration file not found: %s", config_file)
        raise PipelineError(f"Configuration file not found: {config_file}")
    except yaml.YAMLError as e:
        logging.error("Error parsing configuration file %s: %s", config_file, e)
        raise PipelineError(f"Error parsing configuration file {config_file}: {e}")

def build_singularity_cmd(image_path, bind_paths, config):
    singularity_exe = get_tool_path("singularity", config.get("tool_paths", {}))
    cmd = [singularity_exe, "exec"]
    
    unique_bind_paths = set()
    for path_item in bind_paths:
        if path_item and os.path.exists(os.path.dirname(path_item)):
             unique_bind_paths.add(os.path.abspath(os.path.dirname(path_item)))
        elif path_item and os.path.exists(path_item):
            unique_bind_paths.add(os.path.abspath(path_item))

    if 'output_dir' in config and os.path.exists(config['output_dir']):
        unique_bind_paths.add(os.path.abspath(config['output_dir']))

    for bind_p in unique_bind_paths:
        cmd.extend(["-B", f"{bind_p}:{bind_p}"])
    
    cmd.append(image_path)
    return cmd

def get_rscript_path(config):
    rscript_exe = config.get("tool_paths", {}).get("rscript", "Rscript")
    if not shutil.which(rscript_exe):
        logging.warning(f"Rscript executable '{rscript_exe}' not found in PATH. Ensure R is installed and configured.")
    return rscript_exe

def get_threads_for_tool(tool_name, main_config, tool_specific_config):
    threads = tool_specific_config.get('threads')
    if threads is None:
        threads = main_config.get('global_threads', 1)
    return int(threads)

def get_memory_for_tool(tool_context_name, main_config, tool_specific_config, memory_gb_key):
    memory_gb = tool_specific_config.get(memory_gb_key)
    if memory_gb is None:
        memory_gb = main_config.get('global_memory_gb')

    if memory_gb is not None:
        try:
            return int(float(memory_gb) * (1024**3))
        except ValueError:
            logging.error(f"Invalid memory format for '{memory_gb_key}' in {tool_context_name}: {memory_gb}. Using no specific limit.")
            return None
    return None