import slotis_commands as sc
import time
import socket  # Import the socket module

def listen_for_commands(client_socket, command):
    file_name = None
    print("Listening for command")

    if len(command.split()) == 1:
        if command == 'gain':
            print(command)
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.get_gain(client_socket)
            time.sleep(2)
            file_name = None

        if command == 'shutter':
            print(command)
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.get_shutter(client_socket)
            time.sleep(2)
            file_name = None

        if command == 'temp':
            print(command)
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.get_temp(client_socket)
            time.sleep(2)
            file_name = None

        if command == 'rois':
            print(command)
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.get_temp(client_socket)
            time.sleep() 
            file_name = None      
        
        if command == 'exptime':
            print(command)
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.get_exptime(client_socket)
            time.sleep(2)
            file_name = None

        if command == 'expose':
            print(command)
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.expose(client_socket)
            time.sleep(2)
            file_name = 'exposure_file.raw'
            sc.send_file(client_socket, file_name)
            
        elif command == 'bias':
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.bias(client_socket)
            time.sleep(2)
            file_name = 'bias_file.raw'
            sc.send_file(client_socket, file_name)

        elif command == 'dark':
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.dark(client_socket)
            time.sleep(2)
            file_name = 'dark_file.raw'
            sc.send_file(client_socket, file_name)

        elif command == 'status':
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.run_command(client_socket, 'status')
            time.sleep(2)
            file_name = 'status.csv'
        elif command == 'close_socket':
            sc.close_socket(client_socket)
        elif command == 'gfile':
            if file_name:
                file_name = send_file(client_socket, file_name)
                
    elif len(command.split()) > 1:
        command_parts = command.split()
        if command_parts[0] == 'setexp':
            value = command_parts[1]
            time.sleep(2)
            sc.terminate_existing_server()  # Ensure this function is defined elsewhere
            sc.start_server()  # Ensure this function is defined elsewhere
            time.sleep(2)
            sc.setexp(client_socket, value)
            file_name = None
        if command_parts[0] == 'burst':
            print(command)
            value = command_parts[1]
            print(value)
            time.sleep(2)
            sc.terminate_existing_server()
            sc.start_server()
            time.sleep(2)
            sc.burst(client_socket, value)

# def exec_command_TCP(server_ip, server_port):
#     client_socket = sc.open_socket(server_ip, server_port)
#     try:
#         client_socket.settimeout(15)  # Adjust timeout as needed
#         # command = client_socket.recv(1024)  # Receive command
#         command = client_socket.recv(4096)  # Receive command

#         print("Command received: '{}'".format(command))
#         file_name = listen_for_commands(client_socket, command)
#     finally:
#         if 'file_name' in locals() and file_name and os.path.isfile(file_name):
#         # if file_name and os.path.isfile(file_name):  # Check if file_name is not None
#             print('New file: {}'.format(file_name))

#     sc.close_socket(client_socket)

# if __name__ == "__main__":

#     server_ip = "10.143.203.114"  # Replace with server IP address
#     server_port = 12345
#     exec_command_TCP(server_ip, server_port)
def exec_command_TCP(server_ip, server_port, num_commands=4):  # Default to 3 commands (2 expose + 1 exptime)
    for i in range(num_commands):
        print("\nAttempting connection {} of {}".format(i+1, num_commands))
        client_socket = sc.open_socket(server_ip, server_port)
        client_socket.settimeout(15)  # 15 second timeout

        try:
            command = client_socket.recv(1024)  # Receive command
            if not command:
                print("Received empty command, stopping.")
                break

            print("Command received: '{}'".format(command))
            file_name = listen_for_commands(client_socket, command)

            if 'file_name' in locals() and file_name and os.path.isfile(file_name):
                print('New file: {}'.format(file_name))
                print(os.path.getsize(file_name))

        finally:
            sc.close_socket(client_socket)
            print("Socket closed, waiting for next command...")

    # except Exception as e:
    #     print("Error during command {}: {}".format(i+1, str(e)))
    #     continue

if __name__ == "__main__":
    # server_ip = "10.143.203.114"  # Replace with server IP address
    # server_ip = "10.130.133.215" #ethernet
    server_ip = "10.132.250.92" 

    # server_ip = "10.132.133.215"
    server_port = 80
    exec_command_TCP(server_ip, server_port)
    # exec_command_TCP(server_ip, server_port)

        # server_ip = "0.0.0.0"  # Replace with server IP address
    # server_ip = "192.168.0.125"  # Replace with server IP address
    # server_ip = "192.168.0.111"   # Replace with server IP address



# def exec_command_TCP(server_ip, server_port):
#     client_socket = sc.open_socket(server_ip, server_port)
#     try:
#         client_socket.settimeout(60)  # Adjust timeout as needed
#         print("Connected to {}:{}".format(server_ip, server_port))

#         try:
#             print("Waiting for command...")
#             command = client_socket.recv(4096)  # Receive command
#             print("Command received: '{}'".format(command))
#             file_name = listen_for_commands(client_socket, command)
#             if file_name and os.path.isfile(file_name):
#                 new_file_name = 'expose_file.raw'
#                 os.rename(file_name, new_file_name)
#                 print('New file: {}'.format(new_file_name))
#                 client_socket.sendall("Exposure completed successfully")
#             else:
#                 client_socket.sendall("Exposure failed")
#         except socket.timeout:
#             print("Timeout occurred while waiting for command.")
#             client_socket.sendall("Exposure failed")
#         except Exception as e:
#             print("An error occurred: {}".format(e))
#             client_socket.sendall("Exposure failed")
#         time.sleep(2)  # Give some time before receiving the next command
#     finally:
#         sc.close_socket(client_socket)
#         print("Socket closed.")

# if __name__ == "__main__":
#     server_ip = "10.143.203.114"  # Replace with server IP address
#     server_port = 12345
#     exec_command_TCP(server_ip, server_port)