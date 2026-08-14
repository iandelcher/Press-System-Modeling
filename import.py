import requests

def send_get_request(url):
    headers = {
        "X-Forwarded-For": "34.208.244.242",
        "Client-IP": "34.208.244.242",
        "True-Client-IP": "34.208.244.242"
    
    }
    response = requests.get(url, headers=headers)
    return response

if __name__ == "__main__":
    while True:
        url = input("Paste the URL here (or type 'exit' to quit): ")
        if url.lower() == 'exit':
            break
        response = send_get_request(url)
        print(f"Status Code: {response.status_code}")
        print(f"Response Text: {response.text}")