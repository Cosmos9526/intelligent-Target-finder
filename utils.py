import requests
import sys
import time

def make_request(url, method="GET", params=None, json_data=None, headers=None, retries=5, backoff_factor=2.0):
    """
    Unified request handler with error checking and retries for 5xx/429.
    """
    if headers is None:
        headers = {}
    if 'User-Agent' not in headers:
        headers['User-Agent'] = 'BiopharmaIntelligencebot/1.0 (mailto:admin@example.com)'

    # Use a shared session if available, otherwise create a new one (less efficient)
    # Ideally, we should have a global session.
    # We will use a function attribute to store a singleton session for this module.
    if not hasattr(make_request, "session"):
        make_request.session = requests.Session()
    
    session = make_request.session

    for attempt in range(retries):
        try:
            if method == "GET":
                response = session.get(url, params=params, headers=headers)
            elif method == "POST":
                response = session.post(url, json=json_data, headers=headers)
            else:
                raise ValueError(f"Unsupported method: {method}")

            if response.status_code == 204:
                return None
            response.raise_for_status()
            return response.json()
            
        except requests.exceptions.RequestException as e:
            # Check if we should retry (Server Error or Rate Limit)
            status_code = e.response.status_code if e.response else None
            if attempt < retries - 1 and (status_code in [500, 502, 503, 504, 429]):
                sleep_time = backoff_factor * (2 ** attempt)
                # print(f"Retrying {url} (Status: {status_code})... Sleep {sleep_time}s", file=sys.stderr)
                time.sleep(sleep_time)
                continue
            
            # Final attempt failed or non-retryable HTTP error
            print(f"Error accessing {url}: {e}", file=sys.stderr)
            try:
                 print(f"Response body: {e.response.text}", file=sys.stderr)
            except: 
                 pass
            return None
            
        except requests.exceptions.ConnectionError as e:
            # Retry on connection errors
            if attempt < retries - 1:
                sleep_time = backoff_factor * (2 ** attempt)
                # print(f"Retrying {url} (Connection Error)... Sleep {sleep_time}s", file=sys.stderr)
                time.sleep(sleep_time)
                continue
            
            # Final attempt failed
            print(f"Error accessing {url}: {e}", file=sys.stderr)
            return None

        except requests.exceptions.RequestException as e:
            # Catch any other requests-related errors not covered above
            print(f"An unexpected request error occurred for {url}: {e}", file=sys.stderr)
            if 'response' in locals() and response is not None:
                 print(f"Response body: {response.text}", file=sys.stderr)
            return None
        
        except Exception as e:
            # Catch any other unexpected errors
            print(f"An unexpected error occurred for {url}: {e}", file=sys.stderr)
            return None
