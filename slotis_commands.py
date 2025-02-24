import socket
import subprocess
import os
import csv
import argparse
import re
import signal
import time

def open_socket(server_ip, server_port):
    """Create and return a socket object connected to the specified server."""
    client_socket = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    client_socket.connect((server_ip, server_port))
    print("Connected to {}:{}".format(server_ip, server_port))
    return client_socket

def start_server():
    # subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/camserver_cit; exec bash"])
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/camserver_cit > output.txt 2>&1; exec bash"])


def terminate_existing_server():
    result = subprocess.Popen(
        ["pgrep", "-f", "./bin/camserver_cit"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE
    )
    stdout, stderr = result.communicate()  # Get output and error
    if stdout:
        pid = stdout.strip().split('\n')[0]  # Split output by new lines
        os.kill(int(pid), signal.SIGTERM)  # Terminate each process
        print("Terminated existing server process with PID: {}".format(pid))
        time.sleep(1)  # Wait a moment for the processes to terminate

# def get_rois(client_socket):
#     print("Getting existing rois...")
#     subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit rois; sleep 5; pkill -f 'camserver_cit'; exit"])

def get_gain(client_socket):
    print("Getting current gain...")
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit analog_gain; sleep 5; pkill -f 'camserver_cit'; exit"])
   
def get_exptime(client_socket):
    print("Getting current exptime...")
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit exptime; sleep 5; pkill -f 'camserver_cit'; exit"])

def get_temp(client_socket):
    print("Getting current temp...")
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit temp; sleep 5; pkill -f 'camserver_cit'; exit"])

def get_shutter(client_socket):
    print("Getting current exptime...")
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit shutter_mode; sleep 5; pkill -f 'camserver_cit'; exit"])

def getvars(client_socket, var):
     process = subprocess.Popen(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit {}; sleep 5; pkill -f 'camserver_cit'; exit"]).format(var)

def status(client_socket):
    print("Getting status information...")
    server_process = subprocess.Popen(["gnome-terminal", "--", "bash", "-c", "./bin/camserver_cit > output.txt 2>&1; exec bash"])
    time.sleep(2)
    status_process = subprocess.Popen(["gnome-terminal", "--", "bash", "-c", 
                    "truncate -s 0 status.txt; "  
                    "temp_output=$(./bin/cam_cit temp); "
                    "analog_gain_output=$(./bin/cam_cit analog_gain); "
                    "exptime_output=$(./bin/cam_cit exptime); "
                    "shutter_mode_output=$(./bin/cam_cit shutter_mode); "  
                    "echo \"temp = $temp_output\" >> status.txt; "
                    "echo \"analog_gain = $analog_gain_output\" >> status.txt; "
                    "echo \"exptime = $exptime_output\" >> status.txt; "
                    "echo \"shutter_mode = $shutter_mode_output\" >> status.txt; "  # Append shutter mode output
                    "exec bash"])
    time.sleep(2)
    status_process.wait()
    server_process.terminate()
    print("Status data acquired")
    status_message = "Data acquired successfully"
    client_socket.sendall(status_message.encode())

def generate_csv(client_socket, csv_filename):
    # Read the data from status.txt
    with open("status.txt", "r") as txt_file:
        lines = txt_file.readlines()
    # Prepare the data for CSV by extracting the values
    data = {}
    for line in lines:
        key, value = line.strip().split(" = ")
        data[key] = value
    # Write the data to a CSV file (for Python 2, use 'wb' mode)
    with open(csv_filename, "wb") as csv_file:  # Open in binary mode 'wb'
        writer = csv.writer(csv_file)
        # Write the header
        writer.writerow(data.keys())
        # Write the row with the values
        writer.writerow(data.values())
        return csv_filename

def send_status(client_socket, csv_filename):
    status(client_socket)
    csv_filename = generate_csv(client_socket, csv_filename)
    send_file(client_socket)

def expose(client_socket):
    print("Taking exposure...")
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit expose; sleep 5; pkill -f 'camserver_cit'; exit"])
    print("Science image acquired, .raw file generated")
    status_message = "Exposure completed successfully"
    client_socket.sendall(status_message.encode())
    file_name = 'exposure_file.raw'
    return file_name

def burst(client_socket, image_number):
    print("Taking {} images...".format(image_number))
    command = ["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit burst {}; sleep 5; pkill -f 'camserver_cit'; exit".format(image_number)]
    subprocess.call(command)
    status_message = "Number of images is: {}".format(image_number)
    client_socket.sendall(status_message.encode())

def setexp(client_socket, exposure_time):
    print('Setting exposure time to: {}'.format(exposure_time))
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit exptime {}; sleep 5; pkill -f 'camserver_cit'; exit".format(exposure_time)])
    status_message = "Exposure time is: {}".format(exposure_time)
    client_socket.sendall(status_message.encode())

def bias(client_socket):
    print("Taking bias...")
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit bias; sleep 5; pkill -f 'camserver_cit'; exit"])
    print("Bias image acquired, .raw file generated")
    status_message = "Bias completed successfully"
    client_socket.sendall(status_message.encode())
    file_name = 'bias_file.raw'
    return file_name

def dark(client_socket):
    print("Taking dark...")
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit dark; sleep 5; pkill -f 'camserver_cit'; exit"])
    print("Dark image acquired, .raw file generated")
    status_message = "Dark completed successfully"
    client_socket.sendall(status_message.encode())
    file_name = 'dark_file.raw'
    return file_name


# def reshape_fits(file_name):
#     print("Reshaping fits file...")
    #import file
    #reshape copmmand

def generate_header(client_socket):
    # terminate_existing_server()
    # start_server()
    # get_gain(client_socket)
    get_exptime(client_socket)
    # get_temp(client_socket)

def send_file(client_socket, file_name):
    """Send a file over the given socket connection."""
    with open('{}'.format(file_name), 'rb') as f:
        print("Sending the file...")
        total_sent = 0
        while True:
            data = f.read(1024)
            # data = f.read(4096)

            if not data:
                break
            client_socket.sendall(data)
            total_sent += len(data)

    print("File sent: {}".format(file_name))
    return file_name

def close_socket(client_socket):
    """Close the socket connection."""
    client_socket.close()
    print("Socket closed.")

def run_command(client_socket, command):
    print("Taking {}...".format(command))
    subprocess.call(["gnome-terminal", "--", "bash", "-c", "./bin/cam_cit {}; sleep 5; pkill -f 'camserver_cit'; exit".format(command)])
    print("{} image acquired, file generated".format(command.capitalize()))
    status_message = "{} completed successfully".format(command.capitalize())  # Added missing closing parenthesis
    client_socket.sendall(status_message.encode())

